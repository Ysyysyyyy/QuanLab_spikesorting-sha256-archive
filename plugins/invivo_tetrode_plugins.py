"""In-vivo Electrophysiology Re-clustering and Quality Metrics Plugin for Phy 2.1.0.

Standard & Literature Basis:
- Phy 2.1.0 Official Architecture (Rossant et al., Nature Neuroscience 2016)
- Wave_clus 3.0 Official Superparamagnetic Clustering (SPC):
  Chaure, Rey & Quian Quiroga, J. Neurophysiology 2018 (DOI: 10.1152/jn.00339.2018;
  official compiled `cluster_64.exe` + `find_temp` + `force_membership_wc` + Haar DWT/KS)
- Hippocampal Large-Scale Sorting & Manual Curation Workflow:
  Tang, Chang, Oliva & Fernandez-Ruiz, Nature Neuroscience 2026
  (DOI: 10.1038/s41593-026-02491-x; MaskedKlustaKwik C++ + CellExplorer metrics)
- MountainSort 5 Official ISO-SPLIT 6 Subdivision (Chung et al., Neuron 2017)
- CellExplorer Biophysical Cell-Type Classification (Petersen et al., Neuron 2021)

Verified Official Phy 2.1.0 Compliance & Crash-Proof Design:
1. Full-Parameter Interactive Qt5 Configuration Dialogs (Per-Parameter & Master Default Toggles):
   Every re-clustering engine opens a scrollable native Qt5 parameter dialog featuring:
   - Master checkbox `[v] 全部使用默认参数 (Use All Defaults)` (press Enter to run defaults immediately)
   - Per-parameter `[v] 默认` checkboxes (uncheck any single parameter to customize only that field)
   - One-click `恢复默认 (Reset Defaults)` button & per-session custom value memory
   - Busy cursor applied strictly AFTER modal dialog acceptance (`with busy_cursor():`)
2. Official Multi-Cluster Live Indexing:
   Uses `controller.supervisor.clustering.spikes_in_clusters(cluster_ids)` so all shortcuts
   support single-cluster and multi-cluster joint re-clustering with 100% spike retention.
3. Official Sparse-Channel-Aligned Feature Extraction:
   Uses `controller._get_spike_features(spike_ids, channel_ids)` (underlying
   `TemplateModel.get_features` with `from_sparse`), with optional `raw_waveforms.npy`
   Haar-DWT + Lilliefors-KS extraction for Wave_clus 3.0 when saved on disk.
4. Official Native Split & Atomic Undo:
   Every engine validates labels and calls `controller.supervisor.actions.split(spike_ids, labels)`
   via `@controller.supervisor.actions.add(..., menu="Clustering")` for full `Ctrl+Z` undo.
5. Windows Qt5/PyQt Crash Protection:
   - Single-threaded UMAP/HDBSCAN (`n_jobs=1`, `core_dist_n_jobs=1`, `init="pca"`) inside Qt slots.
   - Sandboxed `tempfile.TemporaryDirectory` execution with `CREATE_NO_WINDOW` and `stdin=DEVNULL`
     for both `klustakwik.exe` and Wave_clus 3.0 `cluster_64.exe` (zero leftover temp files).

Re-clustering Shortcuts (`Clustering` menu — all with full-parameter customizer dialogs):
- `alt+k` : KlustaKwik Auto BIC (MaskedKlustaKwik C++, full CLI parameters)
- `alt+t` : KlustaKwik Custom Target K (MaskedKlustaKwik C++, default 20, Nat Neurosci 2026)
- `alt+w` : Wave_clus 3.0 SPC (Official `cluster_64.exe` + `find_temp` + `force_membership_wc`)
- `alt+q` : Standardized K-Means Split (full scikit-learn KMeans parameters)
- `u`     : UMAP + HDBSCAN Non-linear Manifold Split (full UMAP + HDBSCAN parameters)
- `i`     : Refractory Period Intruder Peeler (custom refractory window, metric & centroid)
- `x`     : Robust Ledoit-Wolf / MCD Mahalanobis Outlier Stripper (full covariance parameters)
- `b`     : Bayesian GMM-BIC Model Selection Split (1..K BIC search, full GMM parameters)
- `y`     : Official MountainSort 5 ISO-SPLIT 6 Split (subdivision / direct + large-cluster guard)

Dynamic ClusterView Metrics:
- `isi_viol`  : Absolute refractory violation ratio (<1.5 ms)
- `t2p_ms`    : Main-channel waveform trough-to-peak latency (ms)
- `burst_idx` : CellExplorer Burst Index (ACG 3-5 ms mean / 200-300 ms mean)
- `cell_type` : Preliminary biophysical tag (`Pyr`, `Int`, `SUA`, `MUA`)
"""

from __future__ import annotations

from contextlib import nullcontext
from dataclasses import dataclass
import logging
import os
from pathlib import Path
import platform
import shutil
import subprocess
import sys
import tempfile
import traceback
from typing import Any, Sequence

import numpy as np

try:
    from phy import IPlugin, connect
except ImportError:
    class IPlugin:
        pass

    def connect(*args, **kwargs):
        def decorator(f):
            return f
        return decorator

logger = logging.getLogger("phy.plugins.invivo_tetrode")


# =============================================================================
# Declarative Full-Parameter Dialog Framework (Native Phy Qt5)
# =============================================================================
@dataclass(frozen=True)
class ParamSpec:
    """Declarative specification for one configurable algorithm parameter."""

    key: str
    label: str
    kind: str  # "int", "float", "bool", "choice"
    default: Any
    min_val: float | int | None = None
    max_val: float | int | None = None
    step: float | int | None = None
    decimals: int = 3
    choices: tuple[str, ...] = ()
    tooltip: str = ""


# Per-session UI state cache: engine_key -> {"use_default": {k: bool}, "values": {k: Any}}
_SESSION_PARAM_STATE: dict[str, dict[str, dict[str, Any]]] = {}


def get_default_params(specs: Sequence[ParamSpec]) -> dict[str, Any]:
    """Return a clean dict of default parameter values from a sequence of `ParamSpec`."""
    return {sp.key: sp.default for sp in specs}


def _get_busy_cursor_ctx():
    """Return official Phy `busy_cursor()` context manager when available, else no-op."""
    try:
        from phy.gui.qt import busy_cursor

        return busy_cursor()
    except Exception:
        return nullcontext()


def _prompt_engine_params(
    parent_gui: Any,
    engine_key: str,
    title: str,
    subtitle: str,
    specs: Sequence[ParamSpec],
) -> dict[str, Any] | None:
    """Open a scrollable Qt5 full-parameter dialog with master & per-row Default checkboxes.

    Returns resolved `dict[str, Any]` on OK, or `None` if canceled.
    Falls back cleanly to defaults if Qt GUI is unavailable.
    """
    try:
        from PyQt5.QtCore import Qt
        from PyQt5.QtWidgets import (
            QApplication,
            QCheckBox,
            QComboBox,
            QDialog,
            QDialogButtonBox,
            QDoubleSpinBox,
            QFrame,
            QGridLayout,
            QHBoxLayout,
            QLabel,
            QPushButton,
            QScrollArea,
            QSpinBox,
            QVBoxLayout,
            QWidget,
        )
    except Exception as e:
        logger.warning(f"Qt5 dialog unavailable ({e}); using default parameters for {engine_key}.")
        return get_default_params(specs)

    if QApplication.instance() is None:
        return get_default_params(specs)

    parent_widget = parent_gui if isinstance(parent_gui, QWidget) else None
    saved = _SESSION_PARAM_STATE.get(engine_key, {})
    saved_use_def: dict[str, bool] = dict(saved.get("use_default", {}))
    saved_vals: dict[str, Any] = dict(saved.get("values", {}))

    dlg = QDialog(parent_widget)
    dlg.setWindowTitle(title)
    dlg.setMinimumWidth(620)
    dlg.resize(660, min(620, 175 + len(specs) * 34))

    root_layout = QVBoxLayout(dlg)
    root_layout.setSpacing(8)

    sub_lbl = QLabel(subtitle)
    sub_lbl.setWordWrap(True)
    sub_lbl.setStyleSheet("color: #666; font-size: 11px;")
    root_layout.addWidget(sub_lbl)

    top_bar = QHBoxLayout()
    master_cb = QCheckBox("全部使用默认参数 (Use All Defaults)")
    master_cb.setToolTip(
        "勾选：所有参数锁定为官方/推荐默认值（直接按 Enter 即可执行）；\n"
        "取消勾选：解锁全部参数自由调参，也可单独勾选/取消某一行左侧的 [默认] 复选框。"
    )
    reset_btn = QPushButton("恢复默认 (Reset Defaults)")
    top_bar.addWidget(master_cb)
    top_bar.addStretch(1)
    top_bar.addWidget(reset_btn)
    root_layout.addLayout(top_bar)

    sep = QFrame()
    sep.setFrameShape(QFrame.HLine)
    sep.setFrameShadow(QFrame.Sunken)
    root_layout.addWidget(sep)

    scroll = QScrollArea()
    scroll.setWidgetResizable(True)
    scroll.setFrameShape(QFrame.NoFrame)
    content = QWidget()
    grid = QGridLayout(content)
    grid.setHorizontalSpacing(10)
    grid.setVerticalSpacing(6)
    grid.setColumnStretch(0, 0)
    grid.setColumnStretch(1, 3)
    grid.setColumnStretch(2, 2)

    hdr_def = QLabel("<b>默认</b>")
    hdr_name = QLabel("<b>参数 (Parameter)</b>")
    hdr_val = QLabel("<b>取值 (Value)</b>")
    grid.addWidget(hdr_def, 0, 0, alignment=Qt.AlignCenter)
    grid.addWidget(hdr_name, 0, 1)
    grid.addWidget(hdr_val, 0, 2)

    row_controls: dict[str, tuple[ParamSpec, QCheckBox, QWidget]] = {}
    syncing = {"active": False}

    def _set_widget_value(sp: ParamSpec, w: QWidget, val: Any) -> None:
        if sp.kind == "int":
            w.setValue(int(val))
        elif sp.kind == "float":
            w.setValue(float(val))
        elif sp.kind == "bool":
            w.setChecked(bool(val))
        elif sp.kind == "choice":
            idx = w.findText(str(val))
            if idx >= 0:
                w.setCurrentIndex(idx)

    def _get_widget_value(sp: ParamSpec, w: QWidget) -> Any:
        if sp.kind == "int":
            return int(w.value())
        if sp.kind == "float":
            return float(w.value())
        if sp.kind == "bool":
            return bool(w.isChecked())
        if sp.kind == "choice":
            return str(w.currentText())
        return sp.default

    def _sync_master_checkbox() -> None:
        if syncing["active"]:
            return
        syncing["active"] = True
        try:
            states = [cb.isChecked() for _, cb, _ in row_controls.values()]
            if all(states):
                master_cb.setTristate(False)
                master_cb.setCheckState(Qt.Checked)
            elif not any(states):
                master_cb.setTristate(False)
                master_cb.setCheckState(Qt.Unchecked)
            else:
                master_cb.setTristate(True)
                master_cb.setCheckState(Qt.PartiallyChecked)
        finally:
            syncing["active"] = False

    def _make_row_handler(sp: ParamSpec, cb: QCheckBox, w: QWidget):
        def _on_row_toggled(checked: bool) -> None:
            if checked:
                _set_widget_value(sp, w, sp.default)
                w.setEnabled(False)
            else:
                w.setEnabled(True)
            _sync_master_checkbox()

        return _on_row_toggled

    for row_idx, sp in enumerate(specs, start=1):
        row_cb = QCheckBox()
        use_def = saved_use_def.get(sp.key, True)
        row_cb.setChecked(use_def)
        row_cb.setToolTip(f"勾选则使用默认值 ({sp.default})；取消勾选可自定义此参数。")

        lbl = QLabel(sp.label)
        if sp.tooltip:
            lbl.setToolTip(sp.tooltip)

        if sp.kind == "int":
            widget: QWidget = QSpinBox()
            lo = int(sp.min_val) if sp.min_val is not None else -10**9
            hi = int(sp.max_val) if sp.max_val is not None else 10**9
            widget.setRange(lo, hi)
            if sp.step is not None:
                widget.setSingleStep(int(sp.step))
        elif sp.kind == "float":
            widget = QDoubleSpinBox()
            lo_f = float(sp.min_val) if sp.min_val is not None else -1e9
            hi_f = float(sp.max_val) if sp.max_val is not None else 1e9
            widget.setDecimals(int(sp.decimals))
            widget.setRange(lo_f, hi_f)
            if sp.step is not None:
                widget.setSingleStep(float(sp.step))
        elif sp.kind == "bool":
            widget = QCheckBox("启用 (Enabled)")
        elif sp.kind == "choice":
            widget = QComboBox()
            for ch in sp.choices:
                widget.addItem(str(ch))
        else:
            raise ValueError(f"Unsupported ParamSpec kind: {sp.kind!r}")

        if sp.tooltip:
            widget.setToolTip(sp.tooltip)

        init_val = sp.default if use_def else saved_vals.get(sp.key, sp.default)
        _set_widget_value(sp, widget, init_val)
        widget.setEnabled(not use_def)
        row_cb.toggled.connect(_make_row_handler(sp, row_cb, widget))

        grid.addWidget(row_cb, row_idx, 0, alignment=Qt.AlignCenter)
        grid.addWidget(lbl, row_idx, 1)
        grid.addWidget(widget, row_idx, 2)
        row_controls[sp.key] = (sp, row_cb, widget)

    _sync_master_checkbox()

    def _on_master_clicked() -> None:
        if syncing["active"]:
            return
        syncing["active"] = True
        try:
            target_checked = master_cb.checkState() != Qt.Unchecked
            master_cb.setTristate(False)
            master_cb.setCheckState(Qt.Checked if target_checked else Qt.Unchecked)
            for sp, cb, w in row_controls.values():
                cb.blockSignals(True)
                cb.setChecked(target_checked)
                cb.blockSignals(False)
                if target_checked:
                    _set_widget_value(sp, w, sp.default)
                    w.setEnabled(False)
                else:
                    w.setEnabled(True)
        finally:
            syncing["active"] = False

    def _on_reset_defaults() -> None:
        syncing["active"] = True
        try:
            master_cb.setTristate(False)
            master_cb.setCheckState(Qt.Checked)
            for sp, cb, w in row_controls.values():
                cb.blockSignals(True)
                cb.setChecked(True)
                cb.blockSignals(False)
                _set_widget_value(sp, w, sp.default)
                w.setEnabled(False)
        finally:
            syncing["active"] = False

    master_cb.clicked.connect(_on_master_clicked)
    reset_btn.clicked.connect(_on_reset_defaults)

    scroll.setWidget(content)
    root_layout.addWidget(scroll, stretch=1)

    buttons = QDialogButtonBox(QDialogButtonBox.Ok | QDialogButtonBox.Cancel)
    ok_btn = buttons.button(QDialogButtonBox.Ok)
    if ok_btn is not None:
        ok_btn.setText("执行 (Run)")
        ok_btn.setDefault(True)
    cancel_btn = buttons.button(QDialogButtonBox.Cancel)
    if cancel_btn is not None:
        cancel_btn.setText("取消 (Cancel)")
    buttons.accepted.connect(dlg.accept)
    buttons.rejected.connect(dlg.reject)
    root_layout.addWidget(buttons)

    if dlg.exec_() != QDialog.Accepted:
        return None

    result: dict[str, Any] = {}
    new_use_def: dict[str, bool] = {}
    new_vals: dict[str, Any] = {}
    for key, (sp, cb, w) in row_controls.items():
        is_def = cb.isChecked()
        val = sp.default if is_def else _get_widget_value(sp, w)
        result[key] = val
        new_use_def[key] = is_def
        new_vals[key] = val

    _SESSION_PARAM_STATE[engine_key] = {"use_default": new_use_def, "values": new_vals}
    return result


# =============================================================================
# Full Parameter Specifications for All 9 Re-clustering Engines
# =============================================================================
KLUSTAKWIK_AUTO_SPECS: tuple[ParamSpec, ...] = (
    ParamSpec("min_clusters", "MinClusters (最小初始簇数)", "int", 2, 1, 200, 1, tooltip="-MinClusters: 最小起始聚类数。"),
    ParamSpec("max_clusters", "MaxClusters (最大初始簇数)", "int", 12, 2, 500, 1, tooltip="-MaxClusters: 最大起始聚类数。"),
    ParamSpec("max_possible_clusters", "MaxPossibleClusters (允许分裂上限)", "int", 20, 2, 1000, 1, tooltip="-MaxPossibleClusters: 允许分裂产生的最大簇总数。"),
    ParamSpec("n_starts", "nStarts (每簇数重启次数)", "int", 1, 1, 20, 1, tooltip="-nStarts: 每个起始簇数随机初始化运行次数。"),
    ParamSpec("penalty_k", "PenaltyK (AIC 线性惩罚系数)", "float", 0.0, 0.0, 10.0, 0.1, 3, tooltip="-PenaltyK: 参数数量线性惩罚系数（0.0 为纯 BIC，1.0 为 AIC）。"),
    ParamSpec("penalty_k_log_n", "PenaltyKLogN (BIC 惩罚系数)", "float", 1.0, 0.0, 10.0, 0.1, 3, tooltip="-PenaltyKLogN: BIC 惩罚权重（默认 1.0；调小更易拆分，调大更保守）。"),
    ParamSpec("split_first", "SplitFirst (首次分裂迭代步)", "int", 20, 1, 500, 5, tooltip="-SplitFirst: 允许第一次尝试分裂簇的迭代次数。"),
    ParamSpec("split_every", "SplitEvery (分裂检查间隔步)", "int", 40, 1, 500, 5, tooltip="-SplitEvery: 每隔多少次迭代检查一次簇分裂。"),
    ParamSpec("full_step_every", "FullStepEvery (全量 E 步间隔)", "int", 20, 1, 500, 5, tooltip="-FullStepEvery: 每隔多少次迭代强制执行一次全量 E-step。"),
    ParamSpec("max_iter", "MaxIter (最大 EM 迭代次数)", "int", 10000, 50, 100000, 100, tooltip="-MaxIter: 最大 CEM 迭代上限。"),
    ParamSpec("changed_thresh", "ChangedThresh (变更率阈值)", "float", 0.05, 0.001, 1.0, 0.01, 3, tooltip="-ChangedThresh: 触发全量 E-step 的标签变动比例阈值。"),
    ParamSpec("subset", "Subset (训练子采样步长 1/S)", "int", 1, 1, 100, 1, tooltip="-Subset: 1=全量；>1 表示用 1/Subset 抽样聚类再泛化全量（超大簇可加速）。"),
    ParamSpec("random_seed", "RandomSeed (随机种子)", "int", 42, 0, 999999, 1, tooltip="-RandomSeed: 固定随机数种子以保证可复现。"),
    ParamSpec("timeout_sec", "Timeout (超时秒数)", "int", 300, 10, 3600, 30, tooltip="子进程最长运行时间（秒）。"),
)

KLUSTAKWIK_CUSTOM_SPECS: tuple[ParamSpec, ...] = (
    ParamSpec("min_clusters", "MinClusters (目标最小簇数)", "int", 20, 2, 200, 1, tooltip="Nature Neuroscience 2026 固定 K 预设默认 20。"),
    ParamSpec("max_clusters", "MaxClusters (目标最大簇数)", "int", 20, 2, 500, 1, tooltip="固定 K 重聚时与 MinClusters 相同（默认 20）。"),
    ParamSpec("max_possible_clusters", "MaxPossibleClusters (分裂上限)", "int", 20, 2, 1000, 1, tooltip="允许分裂产生的最大簇总数（至少 >= MaxClusters）。"),
    *KLUSTAKWIK_AUTO_SPECS[3:],
)

WAVECLUS_SPC_SPECS: tuple[ParamSpec, ...] = (
    ParamSpec(
        "features",
        "features (特征源: auto/pca/wav)",
        "choice",
        "auto",
        choices=("auto", "pca", "wav"),
        tooltip="auto: 若目录含全量 raw_waveforms.npy 则自动用官方 Haar DWT+KS 小波特征，否则用 Phy 官方 PC 特征；pca: 强制用 PC；wav: 强制用小波特征。",
    ),
    ParamSpec("mintemp", "mintemp (SPC 最低温度)", "float", 0.00, 0.0, 0.50, 0.01, 3, tooltip="官方 Wave_clus 3.0 默认 0.00。"),
    ParamSpec("maxtemp", "maxtemp (SPC 最高温度)", "float", 0.251, 0.01, 1.00, 0.01, 3, tooltip="官方 Wave_clus 3.0 默认 0.251。"),
    ParamSpec("tempstep", "tempstep (温度扫描步长)", "float", 0.01, 0.001, 0.10, 0.005, 4, tooltip="官方 Wave_clus 3.0 默认 0.01。"),
    ParamSpec("SWCycles", "SWCycles (每温度迭代轮数)", "int", 100, 10, 1000, 10, tooltip="Swendsen-Wang 蒙特卡洛迭代步数（官方默认 100）。"),
    ParamSpec("KNearNeighb", "KNearNeighb (SPC 近邻数 K)", "int", 11, 3, 50, 1, tooltip="构建自旋相互作用图的近邻数（官方默认 11）。"),
    ParamSpec("min_clus", "min_clus (最小簇点数)", "int", 20, 5, 10000, 5, tooltip="find_temp 认定有效簇的最小 spike 数（官方默认 20）。"),
    ParamSpec("c_ov", "c_ov (跨温度去重重叠阈值)", "float", 0.70, 0.10, 1.00, 0.05, 2, tooltip="官方 find_temp.m 跨温度簇包含判据 c_ov（默认 0.70）。"),
    ParamSpec("elbow_min", "elbow_min (相变拐点阈值)", "float", 0.40, 0.05, 1.00, 0.05, 2, tooltip="官方 find_temp.m 超顺磁/顺磁相变边界阈值（默认 0.40）。"),
    ParamSpec("max_spk", "max_spk (SPC 上限点数)", "int", 15000, 500, 200000, 1000, tooltip="直接送入 cluster_64.exe 的最大点数（超出部分自动走官方 force_membership_wc 模板匹配；Wave_clus 批处理默认 40000，交互式默认 15000 兼顾秒级响应）。"),
    ParamSpec("permut", "permut (超上限抽样方式)", "choice", "y", choices=("y", "n"), tooltip="y: 随机置换抽样（官方默认）；n: 取前 max_spk 个点。"),
    ParamSpec("randomseed", "randomseed (SPC 随机种子)", "int", 0, 0, 999999, 1, tooltip="0 = 按时钟随机（官方默认）；>0 传入 ForceRandomSeed 保证完全可复现。"),
    ParamSpec("force_auto", "force_auto (自动强制归属)", "bool", True, tooltip="是否调用官方 force_membership_wc 将未分配 (class 0) 点归入模板半径内。"),
    ParamSpec("template_type", "template_type (模板匹配方法)", "choice", "center", choices=("center", "nn", "mahal", "ml"), tooltip="官方 force_membership_wc.m 四种匹配方式：center（默认）/ nn / mahal / ml。"),
    ParamSpec("template_sdnum", "template_sdnum (最大半径 SD 倍数)", "float", 3.0, 0.5, 20.0, 0.5, 2, tooltip="官方默认 3.0 倍标准差半径。"),
    ParamSpec("template_k", "template_k (nn 模式近邻数)", "int", 10, 1, 50, 1, tooltip="仅 template_type='nn' 生效（官方默认 10）。"),
    ParamSpec("template_k_min", "template_k_min (nn 最小票数)", "int", 10, 1, 50, 1, tooltip="仅 template_type='nn' 生效（官方默认 10）。"),
    ParamSpec("scales", "scales (Haar 小波分解层数)", "int", 4, 1, 6, 1, tooltip="仅小波模式生效（官方默认 4 层 Haar DWT）。"),
    ParamSpec("min_inputs", "min_inputs (最小小波特征数)", "int", 10, 2, 100, 1, tooltip="仅小波模式生效（官方默认 10）。"),
    ParamSpec("max_inputs", "max_inputs (最大小波特征比例/数)", "float", 0.75, 0.1, 256.0, 0.05, 2, tooltip="<1 表示占总系数比例（官方默认 0.75），>=1 表示绝对个数。"),
    ParamSpec("timeout_sec", "Timeout (超时秒数)", "int", 300, 10, 3600, 30, tooltip="cluster_64.exe 子进程最长运行时间（秒）。"),
)

KMEANS_SPECS: tuple[ParamSpec, ...] = (
    ParamSpec("n_clusters", "n_clusters (目标簇数 K)", "int", 2, 2, 50, 1, tooltip="切分的目标 K-Means 簇数量。"),
    ParamSpec("init", "init (中心初始化方式)", "choice", "k-means++", choices=("k-means++", "random"), tooltip="sklearn KMeans 初始化策略。"),
    ParamSpec("n_init", "n_init (随机重启次数)", "int", 10, 1, 100, 1, tooltip="多次初始化取最小惯量（默认 10）。"),
    ParamSpec("max_iter", "max_iter (最大迭代次数)", "int", 300, 10, 5000, 50, tooltip="单次运行最大迭代上限。"),
    ParamSpec("tol", "tol (收敛容差)", "float", 0.0001, 1e-7, 1e-1, 0.0001, 6, tooltip="中心位移收敛阈值。"),
    ParamSpec("standardize", "standardize (Z-score 标准化)", "bool", True, tooltip="聚类前对特征列执行 StandardScaler 标准化。"),
    ParamSpec("random_state", "random_state (随机种子)", "int", 42, 0, 999999, 1, tooltip="固定随机数种子。"),
)

UMAP_HDBSCAN_SPECS: tuple[ParamSpec, ...] = (
    ParamSpec("n_neighbors", "UMAP n_neighbors (局部邻域数)", "int", 15, 2, 200, 1, tooltip="较小值强调局部精细结构，较大值强调全局流形。"),
    ParamSpec("min_dist", "UMAP min_dist (最小嵌入间距)", "float", 0.10, 0.0, 0.99, 0.05, 3, tooltip="控制低维嵌入点云紧致程度（0.0 更紧凑利于密度聚类）。"),
    ParamSpec("n_components", "UMAP n_components (嵌入维度)", "int", 2, 2, 10, 1, tooltip="UMAP 降维目标维度（默认 2）。"),
    ParamSpec("umap_metric", "UMAP metric (距离度量)", "choice", "euclidean", choices=("euclidean", "manhattan", "cosine", "chebyshev"), tooltip="UMAP 邻域图距离度量。"),
    ParamSpec("min_cluster_size", "HDBSCAN min_cluster_size (0=自动)", "int", 0, 0, 100000, 10, tooltip="0 = 自动 max(20, min(max(50, 5%), N//3))；>0 使用指定整数。"),
    ParamSpec("min_samples", "HDBSCAN min_samples (0=自动)", "int", 0, 0, 50000, 5, tooltip="0 = 自动 max(5, min_cluster_size//4)；越大越保守，噪声越多。"),
    ParamSpec("cluster_selection_epsilon", "HDBSCAN epsilon (合并距离)", "float", 0.0, 0.0, 10.0, 0.05, 3, tooltip="小于该距离的微簇会被合并（默认 0.0 禁用）。"),
    ParamSpec("cluster_selection_method", "HDBSCAN selection_method", "choice", "eom", choices=("eom", "leaf"), tooltip="eom: 稳定性优先（默认）；leaf: 细粒度叶子簇。"),
    ParamSpec("max_output_clusters", "max_output_clusters (最大保留簇, 0=不限)", "int", 3, 0, 50, 1, tooltip="最多保留的最大簇数（其余归入残余簇）；0 表示保留 HDBSCAN 全部簇。"),
    ParamSpec("max_umap_samples", "max_umap_samples (大簇抽样上限, 0=全量)", "int", 50000, 0, 500000, 5000, tooltip="超过此点数时均匀抽样跑 UMAP+HDBSCAN 再用 KNN 扩展至全量，防止百万簇卡死 GUI。"),
    ParamSpec("random_state", "random_state (随机种子)", "int", 42, 0, 999999, 1, tooltip="固定随机数种子。"),
)

SHORT_ISI_SPECS: tuple[ParamSpec, ...] = (
    ParamSpec("refr_ms", "refr_ms (绝对不应期阈值 ms)", "float", 1.5, 0.2, 20.0, 0.1, 2, tooltip="小于该时间间隔的成对脉冲视为不应期冲突（默认 1.5 ms）。"),
    ParamSpec("distance_metric", "distance_metric (离群判别距离)", "choice", "euclidean", choices=("euclidean", "mahalanobis"), tooltip="冲突对中优先剥离距中心更远者：euclidean 或 mahalanobis。"),
    ParamSpec("centroid_method", "centroid_method (中心估计方式)", "choice", "median", choices=("median", "mean"), tooltip="主簇中心估计：median（抗离群，默认）或 mean。"),
)

MAHALANOBIS_SPECS: tuple[ParamSpec, ...] = (
    ParamSpec("percentile_threshold", "percentile_threshold (截断百分位 %)", "float", 99.0, 50.0, 99.99, 0.5, 2, tooltip="高于该马氏距离百分位数的外围光晕点被剥离（默认 99.0%）。"),
    ParamSpec("estimator", "estimator (协方差估计器)", "choice", "auto", choices=("auto", "mcd", "ledoit_wolf", "empirical"), tooltip="auto: 样本充足用 MinCovDet 否则 LedoitWolf；也可强制指定。"),
    ParamSpec("support_fraction", "MCD support_fraction (0=自动)", "float", 0.0, 0.0, 1.0, 0.05, 2, tooltip="仅 MCD 生效：0=sklearn 自动，0.51..1.0 为显式核心子集比例。"),
    ParamSpec("use_chi2_floor", "use_chi2_floor (叠加卡方理论下界)", "bool", True, tooltip="取 max(经验百分位, 理论卡方分位)，防止紧凑纯簇被误切。"),
    ParamSpec("random_state", "random_state (随机种子)", "int", 42, 0, 999999, 1, tooltip="MCD 估计器随机种子。"),
)

BIC_GMM_SPECS: tuple[ParamSpec, ...] = (
    ParamSpec("max_components", "max_components (最大高斯成分数)", "int", 2, 2, 12, 1, tooltip="在 1..max_components 之间按 BIC 择优（默认 2 即经典 1 vs 2 检验）。"),
    ParamSpec("delta_bic_threshold", "delta_bic_threshold (BIC 改善阈值)", "float", -10.0, -500.0, 0.0, 2.0, 1, tooltip="Kass-Raftery 强证据准则：要求 BIC(K) - BIC(1) <= 阈值（默认 -10.0）。"),
    ParamSpec("covariance_type", "covariance_type (协方差结构)", "choice", "full", choices=("full", "tied", "diag", "spherical"), tooltip="GaussianMixture 协方差类型（默认 full）。"),
    ParamSpec("reg_covar", "reg_covar (协方差正则项)", "float", 0.001, 1e-6, 1.0, 0.001, 6, tooltip="防止协方差矩阵奇异的对角正则项（默认 1e-3）。"),
    ParamSpec("n_init", "n_init (EM 初始化次数)", "int", 1, 1, 20, 1, tooltip="多次初始化取最大似然解。"),
    ParamSpec("max_iter", "max_iter (最大 EM 迭代数)", "int", 100, 20, 1000, 20, tooltip="单次 EM 最大迭代上限。"),
    ParamSpec("min_cluster_fraction", "min_cluster_fraction (最小簇占比)", "float", 0.05, 0.0, 0.45, 0.01, 3, tooltip="子簇最小占总点数比例保护，防止切出极小噪点簇（默认 0.05）。"),
    ParamSpec("min_cluster_spikes", "min_cluster_spikes (最小簇绝对点数)", "int", 5, 1, 1000, 5, tooltip="子簇最小绝对 spike 数下限（默认 5）。"),
    ParamSpec("random_state", "random_state (随机种子)", "int", 42, 0, 999999, 1, tooltip="固定随机数种子。"),
)

ISOSPLIT_SPECS: tuple[ParamSpec, ...] = (
    ParamSpec("mode", "mode (ISO-SPLIT 模式)", "choice", "subdivision", choices=("subdivision", "direct"), tooltip="subdivision: 官方 MountainSort5 递归细分 (isosplit6_subdivision_method)；direct: 直接调用原生 isosplit6 C++。"),
    ParamSpec("npca_per_subdivision", "npca_per_subdivision (0=自动)", "int", 3, 0, 20, 1, tooltip="仅 subdivision 模式生效：每次递归细分投影的 PCA 维数（默认 3，0=自动 min(10, D)）。"),
    ParamSpec("max_output_clusters", "max_output_clusters (最大保留簇, 0=不限)", "int", 3, 0, 50, 1, tooltip="最多保留的最大簇数（其余归并残余簇）；0 表示保留全部发现的簇。"),
    ParamSpec("max_isosplit_samples", "max_isosplit_samples (大簇抽样上限, 0=全量)", "int", 300000, 0, 2000000, 50000, tooltip="超过此上限时均匀抽样跑 isosplit6 再用 KNN 扩展至全量，防大簇卡顿。"),
)


# =============================================================================
# Helpers: Official Live Multi-Cluster Spike, Sparse Feature & Waveform Retrieval
# =============================================================================
def _normalize_cluster_ids(cluster_ids: int | Sequence[int] | np.ndarray) -> list[int]:
    """Normalize single or multiple selected cluster IDs into a list of ints."""
    if isinstance(cluster_ids, (int, np.integer)):
        return [int(cluster_ids)]
    return [int(c) for c in cluster_ids]


def _get_live_spike_ids(
    controller,
    cluster_ids: int | Sequence[int] | np.ndarray,
) -> np.ndarray:
    """Retrieve 100% live spike IDs across one or more clusters without selector truncation."""
    cids = _normalize_cluster_ids(cluster_ids)
    if not cids:
        return np.zeros(0, dtype=np.int64)

    clustering = getattr(getattr(controller, "supervisor", None), "clustering", None)
    if clustering is not None:
        if hasattr(clustering, "spikes_in_clusters"):
            try:
                spikes = clustering.spikes_in_clusters(cids)
                if spikes is not None and len(spikes) > 0:
                    return np.unique(np.asarray(spikes, dtype=np.int64))
            except Exception as e:
                logger.debug(f"spikes_in_clusters fallback: {e}")

        spc = getattr(clustering, "spikes_per_cluster", None)
        if spc is not None:
            parts = []
            for cid in cids:
                s = spc.get(cid, None)
                if s is not None and len(s) > 0:
                    parts.append(np.asarray(s, dtype=np.int64))
            if parts:
                return np.unique(np.concatenate(parts))

    parts = []
    for cid in cids:
        if hasattr(controller, "get_spike_ids"):
            s = controller.get_spike_ids(cid)
        elif hasattr(controller, "model") and hasattr(controller.model, "get_cluster_spikes"):
            s = controller.model.get_cluster_spikes(cid)
        else:
            s = None
        if s is not None and len(s) > 0:
            parts.append(np.asarray(s, dtype=np.int64))
    if parts:
        return np.unique(np.concatenate(parts))
    return np.zeros(0, dtype=np.int64)


def _get_union_best_channels(controller, cluster_ids: list[int]) -> np.ndarray:
    """Collect ordered union of best channels across selected active clusters."""
    clustering = getattr(getattr(controller, "supervisor", None), "clustering", None)
    spc = getattr(clustering, "spikes_per_cluster", None)

    ordered: list[int] = []
    seen: set[int] = set()
    for cid in cluster_ids:
        if spc is not None:
            s = spc.get(cid, None)
            if s is None or len(s) == 0:
                continue
        if hasattr(controller, "get_best_channels"):
            try:
                ch_ids = controller.get_best_channels(cid)
                for ch in ch_ids:
                    ch_int = int(ch)
                    if ch_int not in seen:
                        seen.add(ch_int)
                        ordered.append(ch_int)
            except Exception as e:
                logger.debug(f"get_best_channels({cid}) skipped: {e}")

    if not ordered:
        n_ch = int(getattr(getattr(controller, "model", None), "n_channels", 1) or 1)
        return np.arange(min(4, n_ch), dtype=np.int64)
    return np.asarray(ordered, dtype=np.int64)


def _extract_cluster_features(
    controller,
    cluster_ids: int | Sequence[int] | np.ndarray,
    spike_ids: np.ndarray,
) -> np.ndarray | None:
    """Extract channel-aligned PC features via official Phy TemplateController/TemplateModel APIs."""
    cids = _normalize_cluster_ids(cluster_ids)
    if len(spike_ids) == 0 or not cids:
        return None

    model = getattr(controller, "model", None)
    if model is None:
        return None

    sf = getattr(model, "sparse_features", None)
    sw = getattr(model, "spike_waveforms", None)

    sf_usable = False
    if sf is not None and getattr(sf, "data", None) is not None:
        if getattr(sf, "rows", None) is None:
            sf_usable = True
        else:
            covered = len(np.intersect1d(spike_ids, sf.rows))
            sf_usable = covered == len(spike_ids)

    X: np.ndarray | None = None
    if sf_usable or sw is not None:
        channel_ids = _get_union_best_channels(controller, cids)
        try:
            if hasattr(controller, "_get_spike_features"):
                bunch = controller._get_spike_features(spike_ids, channel_ids)
                data = getattr(bunch, "data", None) if bunch is not None else None
            elif hasattr(model, "get_features"):
                data = model.get_features(spike_ids, channel_ids)
            else:
                data = None

            if data is not None and data.ndim == 3 and data.shape[0] == len(spike_ids):
                X = np.ascontiguousarray(data.reshape(len(spike_ids), -1), dtype=np.float64)
                np.nan_to_num(X, copy=False, nan=0.0, posinf=0.0, neginf=0.0)
        except Exception as e:
            logger.debug(f"Official feature getter failed, checking amplitude fallback: {e}")
            X = None

    if X is None or X.shape[1] == 0:
        amps = getattr(model, "amplitudes", None)
        if amps is not None and len(amps) > int(np.max(spike_ids)):
            X = np.ascontiguousarray(amps[spike_ids].reshape(-1, 1), dtype=np.float64)
            np.nan_to_num(X, copy=False, nan=0.0, posinf=0.0, neginf=0.0)

    if X is None or X.shape[0] != len(spike_ids) or X.shape[1] == 0:
        return None
    return X


def _extract_optional_full_waveforms(controller, spike_ids: np.ndarray) -> np.ndarray | None:
    """Load per-spike 4-wire waveforms from `raw_waveforms.npy` if saved in the Phy dataset folder."""
    model = getattr(controller, "model", None)
    dir_path = getattr(model, "dir_path", None)
    if dir_path is None or len(spike_ids) == 0:
        return None
    raw_path = Path(dir_path) / "raw_waveforms.npy"
    if not raw_path.is_file():
        return None
    try:
        mm = np.load(raw_path, mmap_mode="r")
        try:
            if mm.ndim < 2 or int(mm.shape[0]) <= int(np.max(spike_ids)):
                return None
            # Concatenate wires in time: (N, T, M) -> (N, M*T) matching Wave_clus 3.0 polytrode layout
            sub = np.asarray(mm[spike_ids], dtype=np.float64)
            if sub.ndim == 3:
                sub = np.transpose(sub, (0, 2, 1)).reshape(len(spike_ids), -1)
            np.nan_to_num(sub, copy=False, nan=0.0, posinf=0.0, neginf=0.0)
            return np.ascontiguousarray(sub, dtype=np.float64)
        finally:
            m = getattr(mm, "_mmap", None)
            if m is not None:
                m.close()
    except Exception as e:
        logger.debug(f"Optional raw_waveforms.npy read skipped: {e}")
        return None


def _sanitize_feature_matrix(features: np.ndarray, min_std: float = 1e-9) -> np.ndarray | None:
    """Clean NaN/Inf values and drop zero-variance columns so clustering backends never crash."""
    if features is None or features.ndim != 2 or features.shape[0] == 0 or features.shape[1] == 0:
        return None
    X = np.array(features, dtype=np.float64, copy=True)
    np.nan_to_num(X, copy=False, nan=0.0, posinf=0.0, neginf=0.0)
    stds = np.std(X, axis=0)
    valid_cols = stds > min_std
    if not np.any(valid_cols):
        return None
    return np.ascontiguousarray(X[:, valid_cols], dtype=np.float64)


def _remap_contiguous_labels(labels: np.ndarray) -> np.ndarray:
    """Remap arbitrary integer cluster IDs into contiguous 0..K-1 np.int32 labels."""
    arr = np.asarray(labels, dtype=np.int64).ravel()
    if len(arr) == 0:
        return np.zeros(0, dtype=np.int32)
    _, inv = np.unique(arr, return_inverse=True)
    return inv.astype(np.int32, copy=False)


def _cap_output_clusters(raw_labels: np.ndarray, max_output_clusters: int, noise_val: int | None = None) -> np.ndarray:
    """Optionally retain top `max_output_clusters` by size (0 = keep all); group remainder into one cluster."""
    arr = np.asarray(raw_labels, dtype=np.int64).ravel()
    if max_output_clusters <= 0:
        return _remap_contiguous_labels(arr)
    unique_valid = [int(l) for l in np.unique(arr) if noise_val is None or l != noise_val]
    if len(unique_valid) <= max_output_clusters and (noise_val is None or noise_val not in arr):
        return _remap_contiguous_labels(arr)
    counts = {l: int(np.sum(arr == l)) for l in unique_valid}
    kept = sorted(unique_valid, key=lambda l: counts[l], reverse=True)[: int(max_output_clusters)]
    lut = {old: new for new, old in enumerate(kept)}
    rem_id = len(kept)
    out = np.array([lut.get(int(l), rem_id) for l in arr], dtype=np.int32)
    return _remap_contiguous_labels(out)


def _safe_split(controller, spike_ids: np.ndarray, labels: np.ndarray, tag: str) -> bool:
    """Safely commit clustering labels to Phy Supervisor with strict shape & undo guarantees."""
    sids = np.asarray(spike_ids, dtype=np.int64).ravel()
    lbls = _remap_contiguous_labels(labels)
    if len(sids) == 0 or len(lbls) != len(sids):
        print(f"[{tag}] Aborted split: mismatched length ({len(lbls)} vs {len(sids)} spikes).")
        return False
    n_sub = int(np.max(lbls)) + 1
    if n_sub < 2:
        print(f"[{tag}] Cluster forms a single unimodal group (no split performed).")
        return False
    counts = np.bincount(lbls)
    print(f"[{tag}] Split {len(sids)} spikes into {n_sub} sub-clusters: {counts.tolist()}")
    controller.supervisor.actions.split(sids, lbls)
    return True


def _extend_subsample_labels_knn(
    X_full: np.ndarray,
    train_inds: np.ndarray,
    train_labels: np.ndarray,
    n_neighbors: int = 15,
) -> np.ndarray:
    """Extend clustered subsample labels to all spikes via distance-weighted KNN."""
    from sklearn.neighbors import KNeighborsClassifier

    n_total = X_full.shape[0]
    k_eff = max(1, min(int(n_neighbors), len(train_inds)))
    knn = KNeighborsClassifier(n_neighbors=k_eff, weights="distance", algorithm="brute", n_jobs=1)
    knn.fit(X_full[train_inds], train_labels)
    out = np.empty(n_total, dtype=np.int32)
    for c_s in range(0, n_total, 50000):
        c_e = min(c_s + 50000, n_total)
        out[c_s:c_e] = knn.predict(X_full[c_s:c_e]).astype(np.int32)
    out[train_inds] = train_labels
    return out


# =============================================================================
# Binary Locators: KlustaKwik & Official Wave_clus 3.0 SPC
# =============================================================================
def _find_klustakwik_executable() -> Path | None:
    """Locate the native MaskedKlustaKwik executable across Phy config, bundled bin/, and PATH."""
    candidates: list[Path] = []
    try:
        from phy.utils.config import phy_config_dir

        candidates.append(Path(phy_config_dir()) / "klustakwik.exe")
        candidates.append(Path(phy_config_dir()) / "bin" / "klustakwik.exe")
        candidates.append(Path(phy_config_dir()) / "KlustaKwik")
    except Exception:
        pass

    here = Path(__file__).resolve().parent
    candidates.extend(
        [
            Path.home() / ".phy" / "klustakwik.exe",
            Path.home() / ".phy" / "bin" / "klustakwik.exe",
            here / "bin" / "klustakwik.exe",
            here.parent / "bin" / "klustakwik.exe",
            here / "klustakwik.exe",
        ]
    )

    for exe_name in ("klustakwik.exe", "KlustaKwik", "klustakwik"):
        found = shutil.which(exe_name)
        if found:
            candidates.append(Path(found))

    for cand in candidates:
        if cand.is_file():
            return cand
    return None


def _expected_waveclus_spc_binary_name() -> str:
    """Return the official Wave_clus 3.0 compiled SPC executable filename for this OS."""
    sys_name = sys.platform.lower()
    is_64 = sys.maxsize > 2**32 or "64" in platform.machine()
    if sys_name.startswith("win"):
        return "cluster_64.exe" if is_64 else "cluster.exe"
    if sys_name == "darwin":
        return "cluster_maci.exe" if is_64 else "cluster_mac.exe"
    return "cluster_linux64.exe" if is_64 else "cluster_linux.exe"


def _find_waveclus_spc_executable() -> Path | None:
    """Locate the official Wave_clus 3.0 compiled SPC binary (`cluster_64.exe`, etc.)."""
    exe_name = _expected_waveclus_spc_binary_name()
    fallback_names = [exe_name]
    if sys.platform.lower().startswith("win") and exe_name == "cluster_64.exe":
        fallback_names.append("cluster.exe")

    candidates: list[Path] = []
    try:
        from phy.utils.config import phy_config_dir

        cfg_dir = Path(phy_config_dir())
        for name in fallback_names:
            candidates.append(cfg_dir / "bin" / name)
            candidates.append(cfg_dir / name)
    except Exception:
        pass

    here = Path(__file__).resolve().parent
    env_wc = os.environ.get("WAVECLUS_PATH")
    for name in fallback_names:
        candidates.extend(
            [
                Path.home() / ".phy" / "bin" / name,
                Path.home() / ".phy" / name,
                here / "wave_clus" / "SPC" / name,
                here.parent / "wave_clus" / "SPC" / name,
                here / "bin" / name,
                here.parent / "bin" / name,
            ]
        )
        if env_wc:
            candidates.append(Path(env_wc) / "SPC" / name)
        found = shutil.which(name)
        if found:
            candidates.append(Path(found))

    for cand in candidates:
        if cand.is_file():
            return cand
    return None


# =============================================================================
# Engine 1: KlustaKwik (MaskedKlustaKwik C++, Full Official CLI Parameters)
# =============================================================================
def _recluster_klustakwik(
    features: np.ndarray,
    min_clusters: int = 2,
    max_clusters: int = 12,
    max_possible_clusters: int = 20,
    n_starts: int = 1,
    penalty_k: float = 0.0,
    penalty_k_log_n: float = 1.0,
    split_first: int = 20,
    split_every: int = 40,
    full_step_every: int = 20,
    max_iter: int = 10000,
    changed_thresh: float = 0.05,
    subset: int = 1,
    random_seed: int = 42,
    timeout_sec: int = 300,
    executable: str | Path | None = None,
) -> np.ndarray:
    """Re-cluster selected spikes via sandboxed official MaskedKlustaKwik C++ executable."""
    n_samples = int(features.shape[0])
    if n_samples < 10:
        return np.zeros(n_samples, dtype=np.int32)

    X = _sanitize_feature_matrix(features)
    if X is None:
        return np.zeros(n_samples, dtype=np.int32)

    exe_path = Path(executable) if executable is not None else _find_klustakwik_executable()
    if exe_path is None or not exe_path.is_file():
        raise FileNotFoundError(
            "Could not locate KlustaKwik executable (`klustakwik.exe`). "
            "Run `python install_phy_plugins.py` to deploy it into `~/.phy/`."
        )

    max_abs = float(np.max(np.abs(X)))
    if not np.isfinite(max_abs) or max_abs <= 0.0:
        return np.zeros(n_samples, dtype=np.int32)
    scale = 100000.0 / max_abs
    fet_int = np.rint(X * scale).astype(np.int64)

    n_dims = int(fet_int.shape[1])
    min_c = max(1, min(int(min_clusters), max(2, n_samples // 5)))
    max_c = max(min_c, min(int(max_clusters), max(min_c, n_samples // 3)))
    max_pos_c = max(max_c, int(max_possible_clusters))

    with tempfile.TemporaryDirectory(prefix="phy_kk_") as tmpdir:
        tmp_path = Path(tmpdir)
        file_base = "tempClustering"
        shank = 1
        fet_path = tmp_path / f"{file_base}.fet.{shank}"
        clu_path = tmp_path / f"{file_base}.clu.{shank}"

        np.savetxt(
            fet_path,
            fet_int,
            fmt="%d",
            delimiter="\t",
            header=str(n_dims),
            comments="",
        )

        cmd = [
            str(exe_path),
            file_base,
            str(shank),
            "-UseDistributional",
            "0",
            "-MinClusters",
            str(min_c),
            "-MaxClusters",
            str(max_c),
            "-MaxPossibleClusters",
            str(max_pos_c),
            "-nStarts",
            str(max(1, int(n_starts))),
            "-PenaltyK",
            f"{float(penalty_k):.6g}",
            "-PenaltyKLogN",
            f"{float(penalty_k_log_n):.6g}",
            "-SplitFirst",
            str(max(1, int(split_first))),
            "-SplitEvery",
            str(max(1, int(split_every))),
            "-FullStepEvery",
            str(max(1, int(full_step_every))),
            "-MaxIter",
            str(max(10, int(max_iter))),
            "-ChangedThresh",
            f"{float(changed_thresh):.6g}",
            "-Subset",
            str(max(1, int(subset))),
            "-RandomSeed",
            str(int(random_seed)),
            "-Screen",
            "0",
            "-Log",
            "0",
        ]

        popen_kwargs: dict[str, Any] = {
            "cwd": tmpdir,
            "stdin": subprocess.DEVNULL,
            "capture_output": True,
            "text": True,
            "timeout": int(timeout_sec),
        }
        if os.name == "nt" and hasattr(subprocess, "CREATE_NO_WINDOW"):
            popen_kwargs["creationflags"] = subprocess.CREATE_NO_WINDOW

        proc = subprocess.run(cmd, **popen_kwargs)
        if proc.returncode != 0:
            err_tail = (proc.stderr or proc.stdout or "").strip()[-400:]
            raise RuntimeError(f"KlustaKwik exited with code {proc.returncode}: {err_tail}")
        if not clu_path.is_file():
            raise RuntimeError(f"KlustaKwik finished without producing {clu_path.name}.")

        raw_clu = np.loadtxt(clu_path, dtype=np.float64).astype(np.int64)
        if raw_clu.ndim != 1 or len(raw_clu) < n_samples + 1:
            raise RuntimeError(
                f"Invalid .clu output length {len(raw_clu)} (expected {n_samples + 1})."
            )
        labels = raw_clu[1 : n_samples + 1]

    return _remap_contiguous_labels(labels)


# =============================================================================
# Engine 2: Pure Official Wave_clus 3.0 SPC (`cluster_64.exe` + `find_temp` + `force_membership_wc`)
# =============================================================================
def _waveclus_haar_wavedec(spikes: np.ndarray, scales: int = 4) -> np.ndarray:
    """Vectorized multi-scale Haar DWT matching official Wave_clus 3.0 `fix_wavedec.m`."""
    inv_sqrt2 = np.float64(1.0 / np.sqrt(2.0))
    approx = np.asarray(spikes, dtype=np.float64)
    details: list[np.ndarray] = []
    for _ in range(max(1, int(scales))):
        lx = approx.shape[1]
        if lx < 2:
            break
        if lx % 2 == 1:
            approx = np.concatenate([approx, approx[:, -1:]], axis=1)
        a_next = (approx[:, 0::2] + approx[:, 1::2]) * inv_sqrt2
        d_next = (approx[:, 1::2] - approx[:, 0::2]) * inv_sqrt2
        details.append(d_next)
        approx = a_next
    parts = [approx] + details[::-1]
    return np.concatenate(parts, axis=1)


def _waveclus_wave_features(
    spikes: np.ndarray,
    scales: int = 4,
    min_inputs: int = 10,
    max_inputs: float = 0.75,
) -> np.ndarray:
    """Official Wave_clus 3.0 `wave_features.m` Haar DWT + 3-sigma-trimmed KS variable selection."""
    from scipy.stats import kstest

    cc = _waveclus_haar_wavedec(spikes, scales=scales)
    n_spk, ls = cc.shape
    max_in = int(np.ceil(max_inputs * ls)) if max_inputs < 1.0 else int(max_inputs)
    max_in = max(1, min(max_in, ls))
    min_in = max(1, min(int(min_inputs), max_in))

    ks = np.zeros(ls, dtype=np.float64)
    for i in range(ls):
        col = cc[:, i]
        sd = float(np.std(col, ddof=1)) if n_spk > 1 else 0.0
        if sd <= 1e-12:
            continue
        mu = float(np.mean(col))
        thr = 3.0 * sd
        aux = col[(col > mu - thr) & (col < mu + thr)]
        if len(aux) > 10:
            aux_sd = float(np.std(aux, ddof=1))
            if aux_sd > 1e-12:
                z = (aux - float(np.mean(aux))) / aux_sd
                ks[i] = float(kstest(z, "norm").statistic)

    ind = np.argsort(ks, kind="mergesort")
    A = ks[ind[ls - max_in :]]
    ncoeff = len(A)
    maxA = float(np.max(A)) if ncoeff > 0 else 0.0
    nd = 10
    inputs = min_in
    if maxA > 0.0 and ncoeff > nd:
        d = (A[nd - 1 :] - A[: ncoeff - nd + 1]) / maxA * (ncoeff / float(nd))
        all_above1 = np.flatnonzero(d >= 1.0)
        if len(all_above1) >= 2:
            aux2 = np.diff(all_above1).astype(np.float64)
            if len(aux2) >= 3:
                smooth = np.convolve(aux2, np.ones(3) / 3.0, mode="same")
                smooth[0] = aux2[0]
                smooth[-1] = aux2[-1]
            else:
                smooth = aux2
            hit = np.flatnonzero(smooth[1:] == 1.0) if len(smooth) > 1 else np.array([], dtype=np.int64)
            if len(hit) > 0:
                thr_knee = int(all_above1[int(hit[0])]) + (nd // 2)
                inputs = max_in - thr_knee
    inputs = max(min_in, min(int(inputs), max_in))
    selected_cols = ind[ls - 1 : ls - inputs - 1 : -1] if inputs < ls else ind[::-1]
    return np.ascontiguousarray(cc[:, selected_cols], dtype=np.float64)


def _waveclus_find_temp(
    tree: np.ndarray,
    clu: np.ndarray,
    min_clus: int = 20,
    c_ov: float = 0.7,
    elbow_min: float = 0.4,
    mintemp: float = 0.0,
) -> tuple[np.ndarray, np.ndarray]:
    """Exact port of official Wave_clus 3.0.3 `find_temp.m` (Chaure et al., 2018)."""
    tree_2d = np.atleast_2d(np.asarray(tree, dtype=np.float64))
    clu_2d = np.atleast_2d(np.asarray(clu, dtype=np.int64))
    if tree_2d.shape[0] < 2 or tree_2d.shape[1] < 5 or clu_2d.shape[0] < 2 or clu_2d.shape[1] < 3:
        return np.zeros(0, dtype=np.int64), np.zeros(0, dtype=np.int64)

    clu_mat = clu_2d[:-1, 2:] + 1  # 1-based cluster IDs matching find_temp.m line 8
    y = tree_2d[:, 4]
    if tree_2d.shape[1] > 5:
        diff_rest = np.diff(tree_2d[:, 5:], axis=0)
        maxdiff = np.maximum(np.max(diff_rest, axis=1), 0.0)
    else:
        maxdiff = np.zeros(tree_2d.shape[0] - 1, dtype=np.float64)

    denom = np.where(y[:-1] > 0.0, y[:-1], np.nan)
    prop = (y[1:] + maxdiff) / denom
    below = np.flatnonzero(prop < float(elbow_min))
    aux: int | None = int(below[0]) + 1 if len(below) > 0 else None

    # Exact guard from find_temp.m lines 19-21 (1-based aux==2 corresponds to 0-based aux==1)
    if aux is not None and float(mintemp) == 0.0 and aux == 1:
        below2 = np.flatnonzero(prop[1:] < float(elbow_min))
        aux = int(below2[0]) + 2 if len(below2) > 0 else None

    tree_sub = tree_2d[:-1, 4:]
    n_t, n_c = tree_sub.shape
    clus = tree_sub >= float(min_clus)
    dt = np.diff(tree_sub, axis=0)
    dt_mask = np.vstack([np.ones((1, n_c), dtype=bool), dt > float(min_clus)])
    clus = clus & dt_mask

    for ii in range(n_t):
        hit = np.flatnonzero(clus[ii])
        if len(hit) > 0:
            clus[ii, : int(hit[-1]) + 1] = True

    if aux is not None and aux < n_t:
        clus[aux:, :] = False

    for ti in range(n_t - 1, -1, -1):
        detect = np.flatnonzero(clus[ti])
        for ci in detect:
            cl = clu_mat[ti] == (int(ci) + 1)
            n_cl = int(np.sum(cl))
            if n_cl == 0:
                continue
            for tj in range(ti - 1, -1, -1):
                toremove = np.flatnonzero(clus[tj])
                for j in toremove:
                    totest = clu_mat[tj] == (int(j) + 1)
                    n_test = int(np.sum(totest))
                    if n_test == 0:
                        continue
                    ov = float(np.sum(cl & totest)) / float(min(n_cl, n_test))
                    if ov >= float(c_ov):
                        clus[tj, int(j)] = False

    # Match MATLAB `[temp, clust_num] = find(clus)` column-major traversal
    temps: list[int] = []
    clust_nums: list[int] = []
    for ci in range(n_c):
        for ti in range(n_t):
            if clus[ti, ci]:
                temps.append(ti)
                clust_nums.append(ci + 1)  # 1-based cluster ID
    return np.asarray(temps, dtype=np.int64), np.asarray(clust_nums, dtype=np.int64)


def _waveclus_force_membership(
    f_in: np.ndarray,
    class_in: np.ndarray,
    f_out: np.ndarray,
    template_type: str = "center",
    template_sdnum: float = 3.0,
    template_k: int = 10,
    template_k_min: int = 10,
) -> np.ndarray:
    """Vectorized exact port of official Wave_clus 3.0 `force_membership_wc.m`."""
    n_out = int(f_out.shape[0])
    if n_out == 0 or len(class_in) == 0:
        return np.zeros(n_out, dtype=np.int32)

    classes = np.sort(np.unique(class_in[class_in > 0]))
    if len(classes) == 0:
        return np.zeros(n_out, dtype=np.int32)

    sdnum = float(template_sdnum)
    out = np.zeros(n_out, dtype=np.int32)

    if template_type == "center":
        centers = np.zeros((len(classes), f_in.shape[1]), dtype=np.float64)
        maxdist = np.zeros(len(classes), dtype=np.float64)
        for idx, c in enumerate(classes):
            fi = f_in[class_in == c]
            centers[idx] = np.mean(fi, axis=0)
            maxdist[idx] = float(np.sqrt(np.sum(np.var(fi, axis=0, ddof=0))))
        radius = sdnum * maxdist
        for s in range(0, n_out, 25000):
            e = min(s + 25000, n_out)
            chunk = f_out[s:e]
            dists = np.sqrt(np.sum((chunk[:, None, :] - centers[None, :, :]) ** 2, axis=2))
            masked = np.where(dists < radius[None, :], dists, np.inf)
            best_idx = np.argmin(masked, axis=1)
            best_val = masked[np.arange(e - s), best_idx]
            valid = np.isfinite(best_val)
            out[s:e] = np.where(valid, classes[best_idx], 0).astype(np.int32)
        return out

    if template_type == "nn":
        from scipy.spatial import cKDTree

        global_sd = float(np.sqrt(np.sum(np.var(f_in, axis=0, ddof=0))))
        r_max = sdnum * global_sd
        k_req = max(1, min(int(template_k), len(class_in)))
        k_min = max(1, min(int(template_k_min), k_req))
        tree = cKDTree(f_in)
        for s in range(0, n_out, 25000):
            e = min(s + 25000, n_out)
            dists, inds = tree.query(f_out[s:e], k=k_req, distance_upper_bound=r_max)
            if k_req == 1:
                dists = dists[:, None]
                inds = inds[:, None]
            n_in = len(class_in)
            for i in range(e - s):
                valid_m = (inds[i] < n_in) & np.isfinite(dists[i])
                if not np.any(valid_m):
                    continue
                nbr_cls = class_in[inds[i, valid_m]]
                vals, cnts = np.unique(nbr_cls, return_counts=True)
                best_j = int(np.argmax(cnts))
                if int(cnts[best_j]) >= k_min:
                    out[s + i] = int(vals[best_j])
        return out

    if template_type == "mahal":
        d_mat = np.full((len(classes), n_out), np.inf, dtype=np.float64)
        maxdist = np.zeros(len(classes), dtype=np.float64)
        dim = f_in.shape[1]
        for idx, c in enumerate(classes):
            fi = f_in[class_in == c]
            mu = np.mean(fi, axis=0)
            cov = np.atleast_2d(np.cov(fi, rowvar=False)) if len(fi) > 1 else np.eye(dim)
            cov = cov + np.eye(dim) * 1e-6
            inv_cov = np.linalg.pinv(cov)
            diff_in = fi - mu
            d_in = np.maximum(np.sum((diff_in @ inv_cov) * diff_in, axis=1), 0.0)
            maxdist[idx] = float(np.sqrt(np.mean(d_in)))
            for s in range(0, n_out, 25000):
                e = min(s + 25000, n_out)
                diff_o = f_out[s:e] - mu
                d_mat[idx, s:e] = np.maximum(np.sum((diff_o @ inv_cov) * diff_o, axis=1), 0.0)
        winner = np.argmin(d_mat, axis=0)
        min_d = d_mat[winner, np.arange(n_out)]
        valid = np.sqrt(min_d) < (sdnum * maxdist[winner])
        out = np.where(valid, classes[winner], 0).astype(np.int32)
        return out

    if template_type == "ml":
        log_prob = np.full((len(classes), n_out), -np.inf, dtype=np.float64)
        dim = f_in.shape[1]
        for idx, c in enumerate(classes):
            fi = f_in[class_in == c]
            mu = np.mean(fi, axis=0)
            cov = np.atleast_2d(np.cov(fi, rowvar=False)) if len(fi) > 1 else np.eye(dim)
            cov = cov + np.eye(dim) * 1e-6
            sign, logdet = np.linalg.slogdet(cov)
            inv_cov = np.linalg.pinv(cov)
            const = -0.5 * (logdet if sign > 0 else 0.0)
            for s in range(0, n_out, 25000):
                e = min(s + 25000, n_out)
                diff_o = f_out[s:e] - mu
                quad = np.sum((diff_o @ inv_cov) * diff_o, axis=1)
                log_prob[idx, s:e] = const - 0.5 * quad
        winner = np.argmax(log_prob, axis=0)
        return classes[winner].astype(np.int32)

    raise ValueError(f"Unknown Wave_clus template_type: {template_type!r}")


def _recluster_waveclus_spc(
    features: np.ndarray,
    waveforms: np.ndarray | None = None,
    feature_mode: str = "auto",
    mintemp: float = 0.0,
    maxtemp: float = 0.251,
    tempstep: float = 0.01,
    SWCycles: int = 100,
    KNearNeighb: int = 11,
    min_clus: int = 20,
    c_ov: float = 0.7,
    elbow_min: float = 0.4,
    max_spk: int = 15000,
    permut: str = "y",
    randomseed: int = 0,
    force_auto: bool = True,
    template_type: str = "center",
    template_sdnum: float = 3.0,
    template_k: int = 10,
    template_k_min: int = 10,
    scales: int = 4,
    min_inputs: int = 10,
    max_inputs: float = 0.75,
    timeout_sec: int = 300,
    executable: str | Path | None = None,
) -> np.ndarray:
    """Pure official Wave_clus 3.0 SPC (`cluster_64.exe` + `find_temp` + `force_membership_wc`)."""
    n_samples = int(features.shape[0])
    if n_samples < max(10, int(min_clus)):
        return np.zeros(n_samples, dtype=np.int32)

    use_wav = (feature_mode == "wav" or feature_mode == "auto") and waveforms is not None and len(waveforms) == n_samples
    if use_wav:
        inspk = _waveclus_wave_features(
            waveforms,
            scales=scales,
            min_inputs=min_inputs,
            max_inputs=max_inputs,
        )
        force_space = waveforms
    else:
        if feature_mode == "wav" and waveforms is None:
            print("[Wave_clus-SPC] raw_waveforms.npy not found in dataset folder; falling back to Phy PC features.")
        inspk = _sanitize_feature_matrix(features)
        if inspk is None:
            return np.zeros(n_samples, dtype=np.int32)
        force_space = inspk

    inspk = _sanitize_feature_matrix(inspk)
    if inspk is None:
        return np.zeros(n_samples, dtype=np.int32)

    exe_path = Path(executable) if executable is not None else _find_waveclus_spc_executable()
    if exe_path is None or not exe_path.is_file():
        raise FileNotFoundError(
            f"Could not locate official Wave_clus 3.0 SPC executable (`{_expected_waveclus_spc_binary_name()}`). "
            "Run `python install_phy_plugins.py` to deploy it into `~/.phy/bin/`."
        )

    max_spk_eff = max(int(min_clus) + 1, int(max_spk))
    n_aux = min(n_samples, max_spk_eff)
    rng_seed = int(randomseed) if int(randomseed) > 0 else None
    rng = np.random.default_rng(rng_seed)

    if permut == "y":
        ipermut = rng.permutation(n_samples)[:n_aux]
        inspk_aux = inspk[ipermut]
    else:
        ipermut = np.arange(n_aux, dtype=np.int64)
        inspk_aux = inspk[:n_aux]

    knn_eff = max(2, min(int(KNearNeighb), n_aux - 1))
    min_t = float(mintemp)
    max_t = max(min_t + float(tempstep), float(maxtemp))
    step_t = max(1e-4, float(tempstep))

    with tempfile.TemporaryDirectory(prefix="phy_wc_spc_") as tmpdir:
        tmp_path = Path(tmpdir)
        data_file = tmp_path / "data_spc.txt"
        out_base = "spc_out"
        run_file = tmp_path / f"{out_base}.run"

        np.savetxt(data_file, inspk_aux, fmt="%.8g")
        run_lines = [
            f"NumberOfPoints: {n_aux}",
            f"DataFile: {data_file.name}",
            f"OutFile: {out_base}",
            f"Dimensions: {inspk_aux.shape[1]}",
            f"MinTemp: {min_t:.6g}",
            f"MaxTemp: {max_t:.6g}",
            f"TempStep: {step_t:.6g}",
            f"SWCycles: {max(1, int(SWCycles))}",
            f"KNearestNeighbours: {knn_eff}",
            "MSTree|",
            "DirectedGrowth|",
            "SaveSuscept|",
            "WriteLables|",
            "WriteCorFile~",
        ]
        if int(randomseed) != 0:
            run_lines.append(f"ForceRandomSeed: {int(randomseed)}")
        run_file.write_text("\n".join(run_lines) + "\n", encoding="ascii")

        popen_kwargs: dict[str, Any] = {
            "cwd": tmpdir,
            "stdin": subprocess.DEVNULL,
            "capture_output": True,
            "text": True,
            "timeout": int(timeout_sec),
        }
        if os.name == "nt" and hasattr(subprocess, "CREATE_NO_WINDOW"):
            popen_kwargs["creationflags"] = subprocess.CREATE_NO_WINDOW

        proc = subprocess.run([str(exe_path), run_file.name], **popen_kwargs)
        if proc.returncode != 0:
            err_tail = (proc.stderr or proc.stdout or "").strip()[-400:]
            raise RuntimeError(f"Wave_clus SPC exited with code {proc.returncode}: {err_tail}")

        lab_path = tmp_path / f"{out_base}.dg_01.lab"
        tree_path = tmp_path / f"{out_base}.dg_01"
        if not lab_path.is_file() or not tree_path.is_file():
            raise RuntimeError("Wave_clus SPC finished without producing .dg_01 / .dg_01.lab outputs.")

        clu = np.loadtxt(lab_path, dtype=np.float64).astype(np.int64)
        tree = np.loadtxt(tree_path, dtype=np.float64)

    temps, clust_nums = _waveclus_find_temp(
        tree=tree,
        clu=clu,
        min_clus=int(min_clus),
        c_ov=float(c_ov),
        elbow_min=float(elbow_min),
        mintemp=min_t,
    )
    if len(clust_nums) == 0:
        return np.zeros(n_samples, dtype=np.int32)

    clu_2d = np.atleast_2d(clu)
    classes = np.zeros(n_samples, dtype=np.int32)
    for c_idx, (ti, cnum) in enumerate(zip(temps, clust_nums), start=1):
        mask_aux = (clu_2d[int(ti), 2 : 2 + n_aux] + 1) == int(cnum)
        classes[ipermut[mask_aux]] = c_idx

    # Compact positive class IDs consecutively 1..K (matching Do_clustering.m lines 583-590)
    pos_ids = np.sort(np.unique(classes[classes > 0]))
    if len(pos_ids) == 0:
        return np.zeros(n_samples, dtype=np.int32)
    for new_c, old_c in enumerate(pos_ids, start=1):
        if old_c != new_c:
            classes[classes == old_c] = new_c

    # Official Do_clustering.m lines 593-601: template matching for remaining/unassigned spikes
    if (n_samples > max_spk_eff or bool(force_auto)) and np.any(classes == 0):
        in_mask = classes > 0
        out_mask = ~in_mask
        f_in = force_space[in_mask]
        f_out = force_space[out_mask]
        class_in = classes[in_mask]
        class_out = _waveclus_force_membership(
            f_in=f_in,
            class_in=class_in,
            f_out=f_out,
            template_type=template_type,
            template_sdnum=template_sdnum,
            template_k=template_k,
            template_k_min=template_k_min,
        )
        classes[out_mask] = class_out

    return _remap_contiguous_labels(classes)


# =============================================================================
# Engine 3: Standardized K-Means Split (Full Parameters)
# =============================================================================
def _recluster_kmeans(
    features: np.ndarray,
    n_clusters: int = 2,
    init: str = "k-means++",
    n_init: int = 10,
    max_iter: int = 300,
    tol: float = 1e-4,
    standardize: bool = True,
    random_state: int = 42,
) -> np.ndarray:
    """Partition selected spikes into `k` K-Means clusters with full scikit-learn control."""
    from sklearn.cluster import KMeans
    from sklearn.preprocessing import StandardScaler

    n_samples = int(features.shape[0])
    if n_samples < 4:
        return np.zeros(n_samples, dtype=np.int32)

    X = _sanitize_feature_matrix(features)
    if X is None:
        return np.zeros(n_samples, dtype=np.int32)

    k = max(2, min(int(n_clusters), n_samples - 1))
    X_in = StandardScaler().fit_transform(X) if standardize else X
    model = KMeans(
        n_clusters=k,
        init=str(init),
        n_init=max(1, int(n_init)),
        max_iter=max(10, int(max_iter)),
        tol=float(tol),
        random_state=int(random_state),
    )
    labels = model.fit_predict(X_in)
    return _remap_contiguous_labels(labels)


# =============================================================================
# Engine 4: Crash-Safe UMAP + HDBSCAN Non-Linear Manifold Density Clustering
# =============================================================================
def _recluster_umap_hdbscan(
    features: np.ndarray,
    n_neighbors: int = 15,
    min_dist: float = 0.1,
    n_components: int = 2,
    umap_metric: str = "euclidean",
    min_cluster_size: int = 0,
    min_samples: int = 0,
    cluster_selection_epsilon: float = 0.0,
    cluster_selection_method: str = "eom",
    max_output_clusters: int = 3,
    max_umap_samples: int = 50000,
    random_state: int = 42,
) -> np.ndarray:
    """Unwrap curved burst manifolds via deterministic single-thread UMAP + HDBSCAN."""
    import hdbscan
    import umap

    n_total = int(features.shape[0])
    if n_total < 25:
        return np.zeros(n_total, dtype=np.int32)

    X = _sanitize_feature_matrix(features)
    if X is None:
        return np.zeros(n_total, dtype=np.int32)

    if int(max_umap_samples) > 0 and n_total > int(max_umap_samples):
        n_fit = int(max_umap_samples)
        fit_inds = (np.arange(0, n_fit, dtype=np.int64) * n_total) // n_fit
        X_fit = X[fit_inds]
    else:
        fit_inds = None
        X_fit = X

    n_fit = int(X_fit.shape[0])
    mcs = int(min_cluster_size) if int(min_cluster_size) > 0 else max(20, min(max(50, int(n_fit * 0.05)), n_fit // 3))
    mcs = max(2, min(mcs, n_fit - 1))
    ms = int(min_samples) if int(min_samples) > 0 else max(5, mcs // 4)
    ms = max(1, min(ms, mcs))
    nn = max(2, min(int(n_neighbors), n_fit - 2))
    n_comp = max(2, min(int(n_components), max(2, X_fit.shape[1])))
    init_mode = "pca" if X_fit.shape[1] >= n_comp else "random"

    reducer = umap.UMAP(
        n_neighbors=nn,
        min_dist=float(min_dist),
        n_components=n_comp,
        metric=str(umap_metric),
        init=init_mode,
        random_state=int(random_state),
        n_jobs=1,  # Prevents Windows PyQt + Numba/OpenMP GUI-thread segfaults
    )
    embedding = reducer.fit_transform(X_fit)

    clusterer = hdbscan.HDBSCAN(
        min_cluster_size=mcs,
        min_samples=ms,
        cluster_selection_epsilon=float(cluster_selection_epsilon),
        cluster_selection_method=str(cluster_selection_method),
        allow_single_cluster=False,
        core_dist_n_jobs=1,
    )
    raw_sub_labels = clusterer.fit_predict(embedding)

    unique_non_noise = [int(l) for l in np.unique(raw_sub_labels) if l != -1]
    if len(unique_non_noise) < 2 and not (-1 in raw_sub_labels and len(unique_non_noise) == 1):
        return np.zeros(n_total, dtype=np.int32)

    fit_labels = _cap_output_clusters(raw_sub_labels, max_output_clusters=int(max_output_clusters), noise_val=-1)
    if fit_inds is not None:
        return _remap_contiguous_labels(_extend_subsample_labels_knn(X, fit_inds, fit_labels))
    return fit_labels


# =============================================================================
# Engine 5: Biophysical Refractory Period Intruder Peeler
# =============================================================================
def _split_short_isi(
    spike_samples: np.ndarray,
    features: np.ndarray,
    sr: float = 40000.0,
    refr_ms: float = 1.5,
    distance_metric: str = "euclidean",
    centroid_method: str = "median",
) -> np.ndarray:
    """Isolate intruder spikes causing refractory violations (<refr_ms) via greedy distance pruning."""
    refr_samples = max(1, int(round(float(refr_ms) / 1000.0 * float(sr))))
    n_spikes = int(len(spike_samples))
    labels = np.zeros(n_spikes, dtype=np.int32)
    if n_spikes < 2:
        return labels

    X = _sanitize_feature_matrix(features)
    if X is None:
        X = np.zeros((n_spikes, 1), dtype=np.float64)

    order = np.argsort(spike_samples, kind="mergesort")
    samples_sorted = np.asarray(spike_samples[order], dtype=np.int64)
    feat_sorted = X[order]

    centroid = np.mean(feat_sorted, axis=0) if centroid_method == "mean" else np.median(feat_sorted, axis=0)
    diff = feat_sorted - centroid
    if distance_metric == "mahalanobis" and feat_sorted.shape[0] > feat_sorted.shape[1] + 2:
        cov = np.atleast_2d(np.cov(feat_sorted, rowvar=False)) + np.eye(feat_sorted.shape[1]) * 1e-4
        inv_cov = np.linalg.pinv(cov)
        dists = np.sqrt(np.maximum(np.sum((diff @ inv_cov) * diff, axis=1), 0.0))
    else:
        dists = np.linalg.norm(diff, axis=1)

    peeled_sorted = np.zeros(n_spikes, dtype=bool)
    for i in range(n_spikes - 1):
        if peeled_sorted[i]:
            continue
        j = i + 1
        while j < n_spikes and (samples_sorted[j] - samples_sorted[i]) < refr_samples:
            if not peeled_sorted[j]:
                if dists[j] >= dists[i]:
                    peeled_sorted[j] = True
                else:
                    peeled_sorted[i] = True
                    break
            j += 1

    labels[order[peeled_sorted]] = 1
    return labels


# =============================================================================
# Engine 6: Robust Ledoit-Wolf Shrinkage / MCD Mahalanobis Outlier Stripping
# =============================================================================
def _robust_mahalanobis_strip(
    features: np.ndarray,
    percentile_threshold: float = 99.0,
    estimator: str = "auto",
    support_fraction: float = 0.0,
    use_chi2_floor: bool = True,
    random_state: int = 42,
) -> np.ndarray:
    """Strip diffuse halo outliers using configurable Mahalanobis covariance estimators."""
    from scipy.stats import chi2
    from sklearn.covariance import LedoitWolf, MinCovDet

    n_samples = int(features.shape[0])
    labels = np.zeros(n_samples, dtype=np.int32)
    if n_samples < 5:
        return labels

    X_valid = _sanitize_feature_matrix(features, min_std=1e-7)
    if X_valid is None:
        return labels
    eff_dim = int(X_valid.shape[1])

    sf = float(support_fraction) if 0.5 < float(support_fraction) <= 1.0 else None
    est = str(estimator)

    try:
        if est == "mcd" or (est == "auto" and n_samples >= eff_dim * 3 and n_samples >= 30):
            mcd = MinCovDet(support_fraction=sf, random_state=int(random_state)).fit(X_valid)
            m_dist = mcd.mahalanobis(X_valid)
        elif est in ("ledoit_wolf", "auto"):
            lw = LedoitWolf().fit(X_valid)
            m_dist = lw.mahalanobis(X_valid)
        else:
            raise RuntimeError("empirical")
    except Exception:
        mean = np.mean(X_valid, axis=0)
        cov = np.atleast_2d(np.cov(X_valid, rowvar=False)) + np.eye(eff_dim) * 1e-4
        inv_cov = np.linalg.pinv(cov)
        diff = X_valid - mean
        m_dist = np.sum((diff @ inv_cov) * diff, axis=1)

    pct_cutoff = float(np.percentile(m_dist, float(percentile_threshold)))
    if use_chi2_floor:
        theoretical_cutoff = float(chi2.ppf(float(percentile_threshold) / 100.0, df=eff_dim))
        cutoff = max(pct_cutoff, theoretical_cutoff)
    else:
        cutoff = pct_cutoff
    labels[m_dist > cutoff] = 1
    return labels


# =============================================================================
# Engine 7: Kass-Raftery BIC Gaussian Mixture Model Split (1..K Search)
# =============================================================================
def _bic_gmm_split(
    features: np.ndarray,
    max_components: int = 2,
    delta_bic_threshold: float = -10.0,
    covariance_type: str = "full",
    reg_covar: float = 1e-3,
    n_init: int = 1,
    max_iter: int = 100,
    min_cluster_fraction: float = 0.05,
    min_cluster_spikes: int = 5,
    random_state: int = 42,
) -> tuple[np.ndarray, bool]:
    """Fit 1..max_components GMMs and split by lowest BIC when delta-BIC <= threshold."""
    from sklearn.mixture import GaussianMixture

    n_samples = int(features.shape[0])
    if n_samples < 25:
        return np.zeros(n_samples, dtype=np.int32), False

    X = _sanitize_feature_matrix(features)
    if X is None:
        return np.zeros(n_samples, dtype=np.int32), False

    k_max = max(2, min(int(max_components), n_samples // max(5, int(min_cluster_spikes))))
    gmm_kwargs = dict(
        covariance_type=str(covariance_type),
        reg_covar=float(reg_covar),
        n_init=max(1, int(n_init)),
        max_iter=max(20, int(max_iter)),
        random_state=int(random_state),
    )
    gmm1 = GaussianMixture(n_components=1, **gmm_kwargs).fit(X)
    bic1 = float(gmm1.bic(X))

    min_count_req = max(int(min_cluster_spikes), int(n_samples * float(min_cluster_fraction)))
    best_bic = bic1
    best_labels: np.ndarray | None = None

    for k in range(2, k_max + 1):
        gmm_k = GaussianMixture(n_components=k, **gmm_kwargs).fit(X)
        bic_k = float(gmm_k.bic(X))
        if (bic_k - bic1) <= float(delta_bic_threshold) and bic_k < best_bic:
            lbl = gmm_k.predict(X)
            counts = np.bincount(lbl)
            if len(counts) >= 2 and int(np.min(counts)) >= min_count_req:
                best_bic = bic_k
                best_labels = _remap_contiguous_labels(lbl)

    if best_labels is not None:
        return best_labels, True
    return np.zeros(n_samples, dtype=np.int32), False


# =============================================================================
# Engine 8: Official MountainSort 5 ISO-SPLIT 6 (Subdivision / Direct)
# =============================================================================
def _isosplit_sensitive(
    features: np.ndarray,
    mode: str = "subdivision",
    npca_per_subdivision: int = 3,
    max_output_clusters: int = 3,
    max_isosplit_samples: int = 300000,
) -> np.ndarray:
    """Official MountainSort 5 ISO-SPLIT 6 clustering with full parameter control."""
    n_total = int(features.shape[0])
    X = _sanitize_feature_matrix(features)
    if X is None or n_total < max(25, X.shape[1] + 2):
        return np.zeros(n_total, dtype=np.int32)

    if int(max_isosplit_samples) > 0 and n_total > int(max_isosplit_samples):
        n_fit = int(max_isosplit_samples)
        fit_inds = (np.arange(0, n_fit, dtype=np.int64) * n_total) // n_fit
        X_fit = X[fit_inds]
    else:
        fit_inds = None
        X_fit = X

    n_fit = int(X_fit.shape[0])
    X_f32 = np.ascontiguousarray(X_fit, dtype=np.float32)
    npca_sub = (
        max(1, min(int(npca_per_subdivision), int(X_f32.shape[1])))
        if int(npca_per_subdivision) > 0
        else max(1, min(10, int(X_f32.shape[1])))
    )

    if mode == "subdivision":
        try:
            from mountainsort5.core.isosplit6_subdivision_method import isosplit6_subdivision_method

            raw_labels = isosplit6_subdivision_method(X=X_f32, npca_per_subdivision=npca_sub)
        except Exception as e:
            logger.debug(f"Subdivision fallback to direct isosplit6 C++: {e}")
            from isosplit6 import isosplit6

            raw_labels = isosplit6(np.ascontiguousarray(X_f32, dtype=np.float64))
    else:
        from isosplit6 import isosplit6

        raw_labels = isosplit6(np.ascontiguousarray(X_f32, dtype=np.float64))

    raw_labels = np.asarray(raw_labels).ravel()
    if len(raw_labels) != n_fit:
        logger.warning(f"ISO-SPLIT 6 returned length {len(raw_labels)} != {n_fit}, returning unimodal.")
        return np.zeros(n_total, dtype=np.int32)

    unique = [int(l) for l in np.unique(raw_labels) if l > 0]
    if len(unique) <= 1:
        return np.zeros(n_total, dtype=np.int32)

    fit_labels = _cap_output_clusters(raw_labels, max_output_clusters=int(max_output_clusters), noise_val=0)
    if fit_inds is not None:
        return _remap_contiguous_labels(_extend_subsample_labels_knn(X, fit_inds, fit_labels))
    return fit_labels


# =============================================================================
# Biophysical Metrics Helpers (O(N log N) Vectorized & Crash-Safe)
# =============================================================================
def _compute_isi_viol(samples: np.ndarray, sr: float, refr_ms: float = 1.5) -> float:
    """Compute fraction of ISIs strictly shorter than absolute refractory period (1.5 ms)."""
    if len(samples) < 2 or sr <= 0.0:
        return 0.0
    s = np.sort(np.asarray(samples, dtype=np.int64))
    dt = np.diff(s)
    refr_samples = max(1, int(round((refr_ms / 1000.0) * sr)))
    n_viol = int(np.sum(dt < refr_samples))
    return round(float(n_viol / max(1, len(dt))), 4)


def _compute_burst_index(samples: np.ndarray, sr: float) -> float:
    """Compute CellExplorer / Nature Neuroscience 2026 Burst Index: mean(ACG 3-5ms) / mean(ACG 200-300ms)."""
    n_spk = int(len(samples))
    if n_spk < 10 or sr <= 0.0:
        return 0.0

    s = np.sort(np.asarray(samples, dtype=np.int64))
    b0 = int(round(0.003 * sr))
    b1 = max(b0 + 1, int(round(0.005 * sr)))
    base0 = int(round(0.200 * sr))
    base1 = max(base0 + 1, int(round(0.300 * sr)))

    burst_count = int(
        np.sum(np.searchsorted(s, s + b1, side="right") - np.searchsorted(s, s + b0, side="left"))
    )
    base_count = int(
        np.sum(np.searchsorted(s, s + base1, side="right") - np.searchsorted(s, s + base0, side="left"))
    )

    if base_count <= 0:
        return 0.0

    rate_burst = burst_count / 2.0
    rate_base = base_count / 100.0
    if rate_base <= 0.0:
        return 0.0
    return round(float(rate_burst / rate_base), 3)


def _compute_t2p_ms(trace: np.ndarray, sr: float) -> float:
    """Compute trough-to-peak duration in ms on the maximum-amplitude channel trace."""
    if trace.ndim != 1 or len(trace) < 3 or sr <= 0.0:
        return 0.0
    trough_idx = int(np.argmin(trace))
    if trough_idx >= len(trace) - 1:
        return 0.0
    peak_idx = trough_idx + int(np.argmax(trace[trough_idx:]))
    return round(float((peak_idx - trough_idx) / sr * 1000.0), 3)


# =============================================================================
# Main Phy Controller Plugin: TetrodeReclusterPlugin
# =============================================================================
class TetrodeReclusterPlugin(IPlugin):
    """Adds full-parameter official re-clustering engines (KlustaKwik, Wave_clus 3.0 SPC, K-Means, UMAP+HDBSCAN, ISI, Mahalanobis, BIC-GMM, ISO-SPLIT 6)."""

    def attach_to_controller(self, controller):
        def _prepare_selection(tag: str, min_spikes: int = 25):
            cluster_ids = _normalize_cluster_ids(getattr(controller.supervisor, "selected", []))
            if not cluster_ids:
                print(f"[{tag}] No cluster selected.")
                return None, None
            spike_ids = _get_live_spike_ids(controller, cluster_ids)
            if len(spike_ids) < min_spikes:
                print(
                    f"[{tag}] Selected clusters {cluster_ids} have only {len(spike_ids)} spikes (< {min_spikes}), skipping."
                )
                return None, None
            return cluster_ids, spike_ids

        @connect
        def on_gui_ready(sender, gui):
            # --- Action 1: KlustaKwik Auto BIC (Shortcut: 'alt+k') ---
            @controller.supervisor.actions.add(shortcut="alt+k", menu="Clustering", set_busy=False)
            def recluster_klustakwik_auto():
                """MaskedKlustaKwik C++ Auto BIC (Full-Parameter Customizer)."""
                tag = "KlustaKwik-Auto"
                try:
                    cluster_ids, spike_ids = _prepare_selection(tag, min_spikes=20)
                    if spike_ids is None:
                        return
                    p = _prompt_engine_params(
                        gui,
                        "klustakwik_auto",
                        f"[{tag}] 参数设置",
                        f"已选簇 {cluster_ids}（共 {len(spike_ids):,} spikes）| 官方 MaskedKlustaKwik C++ 自动 BIC 聚类",
                        KLUSTAKWIK_AUTO_SPECS,
                    )
                    if p is None:
                        return
                    with _get_busy_cursor_ctx():
                        X = _extract_cluster_features(controller, cluster_ids, spike_ids)
                        if X is None:
                            print(f"[{tag}] Clusters {cluster_ids}: Features unavailable.")
                            return
                        labels = _recluster_klustakwik(X, **p)
                        _safe_split(controller, spike_ids, labels, tag)
                except Exception as e:
                    print(f"[{tag}] Execution error: {e}")
                    traceback.print_exc()

            # --- Action 2: KlustaKwik Custom Target K (Shortcut: 'alt+t') ---
            @controller.supervisor.actions.add(shortcut="alt+t", menu="Clustering", set_busy=False)
            def recluster_klustakwik_custom():
                """MaskedKlustaKwik C++ Custom K (Nat Neurosci 2026 Preset, Full-Parameter Customizer)."""
                tag = "KlustaKwik-Custom"
                try:
                    cluster_ids, spike_ids = _prepare_selection(tag, min_spikes=20)
                    if spike_ids is None:
                        return
                    p = _prompt_engine_params(
                        gui,
                        "klustakwik_custom",
                        f"[{tag}] 参数设置",
                        f"已选簇 {cluster_ids}（共 {len(spike_ids):,} spikes）| MaskedKlustaKwik 固定簇数预设（默认 K=20）",
                        KLUSTAKWIK_CUSTOM_SPECS,
                    )
                    if p is None:
                        return
                    with _get_busy_cursor_ctx():
                        X = _extract_cluster_features(controller, cluster_ids, spike_ids)
                        if X is None:
                            print(f"[{tag}] Clusters {cluster_ids}: Features unavailable.")
                            return
                        labels = _recluster_klustakwik(X, **p)
                        _safe_split(controller, spike_ids, labels, tag)
                except Exception as e:
                    print(f"[{tag}] Execution error: {e}")
                    traceback.print_exc()

            # --- Action 3: Pure Official Wave_clus 3.0 SPC (Shortcut: 'alt+w') ---
            @controller.supervisor.actions.add(shortcut="alt+w", menu="Clustering", set_busy=False)
            def recluster_waveclus_spc():
                """Official Wave_clus 3.0 SPC (`cluster_64.exe` + `find_temp` + `force_membership_wc`)."""
                tag = "Wave_clus-3.0-SPC"
                try:
                    cluster_ids, spike_ids = _prepare_selection(tag, min_spikes=20)
                    if spike_ids is None:
                        return
                    p = _prompt_engine_params(
                        gui,
                        "waveclus_spc",
                        f"[{tag}] 官方全参数设置",
                        f"已选簇 {cluster_ids}（共 {len(spike_ids):,} spikes）| 纯官方 Wave_clus 3.0 cluster_64.exe 超顺磁聚类 (SPC) + find_temp + force_membership_wc",
                        WAVECLUS_SPC_SPECS,
                    )
                    if p is None:
                        return
                    with _get_busy_cursor_ctx():
                        X = _extract_cluster_features(controller, cluster_ids, spike_ids)
                        if X is None:
                            print(f"[{tag}] Clusters {cluster_ids}: Features unavailable.")
                            return
                        feat_mode = str(p.pop("features"))
                        wfs = _extract_optional_full_waveforms(controller, spike_ids) if feat_mode in ("auto", "wav") else None
                        labels = _recluster_waveclus_spc(X, waveforms=wfs, feature_mode=feat_mode, **p)
                        _safe_split(controller, spike_ids, labels, tag)
                except Exception as e:
                    print(f"[{tag}] Execution error: {e}")
                    traceback.print_exc()

            # --- Action 4: K-Means Clustering (Shortcut: 'alt+q') ---
            @controller.supervisor.actions.add(shortcut="alt+q", menu="Clustering", set_busy=False)
            def recluster_kmeans():
                """Standardized K-Means Split (Full-Parameter Customizer)."""
                tag = "K-Means"
                try:
                    cluster_ids, spike_ids = _prepare_selection(tag, min_spikes=4)
                    if spike_ids is None:
                        return
                    p = _prompt_engine_params(
                        gui,
                        "kmeans",
                        f"[{tag}] 参数设置",
                        f"已选簇 {cluster_ids}（共 {len(spike_ids):,} spikes）| scikit-learn K-Means 聚类",
                        KMEANS_SPECS,
                    )
                    if p is None:
                        return
                    with _get_busy_cursor_ctx():
                        X = _extract_cluster_features(controller, cluster_ids, spike_ids)
                        if X is None:
                            print(f"[{tag}] Clusters {cluster_ids}: Features unavailable.")
                            return
                        labels = _recluster_kmeans(X, **p)
                        _safe_split(controller, spike_ids, labels, tag)
                except Exception as e:
                    print(f"[{tag}] Execution error: {e}")
                    traceback.print_exc()

            # --- Action 5: UMAP + HDBSCAN Manifold Split (Shortcut: 'u') ---
            @controller.supervisor.actions.add(shortcut="u", menu="Clustering", set_busy=False)
            def recluster_umap():
                """UMAP + HDBSCAN Non-linear Manifold Split (Full-Parameter Customizer)."""
                tag = "UMAP+HDBSCAN"
                try:
                    cluster_ids, spike_ids = _prepare_selection(tag, min_spikes=25)
                    if spike_ids is None:
                        return
                    p = _prompt_engine_params(
                        gui,
                        "umap_hdbscan",
                        f"[{tag}] 参数设置",
                        f"已选簇 {cluster_ids}（共 {len(spike_ids):,} spikes）| 单线程 Windows Qt 安全 UMAP + HDBSCAN 流形聚类",
                        UMAP_HDBSCAN_SPECS,
                    )
                    if p is None:
                        return
                    with _get_busy_cursor_ctx():
                        X = _extract_cluster_features(controller, cluster_ids, spike_ids)
                        if X is None:
                            print(f"[{tag}] Clusters {cluster_ids}: Features unavailable.")
                            return
                        labels = _recluster_umap_hdbscan(X, **p)
                        _safe_split(controller, spike_ids, labels, tag)
                except Exception as e:
                    print(f"[{tag}] Execution error: {e}")
                    traceback.print_exc()

            # --- Action 6: Split Short ISI Refractory Peeler (Shortcut: 'i') ---
            @controller.supervisor.actions.add(shortcut="i", menu="Clustering", set_busy=False)
            def split_short_isi_action():
                """Biophysical Refractory Period Intruder Peeler (Full-Parameter Customizer)."""
                tag = "RefractoryPeeler"
                try:
                    cluster_ids, spike_ids = _prepare_selection(tag, min_spikes=5)
                    if spike_ids is None:
                        return
                    p = _prompt_engine_params(
                        gui,
                        "short_isi",
                        f"[{tag}] 参数设置",
                        f"已选簇 {cluster_ids}（共 {len(spike_ids):,} spikes）| 生物物理绝对不应期冲突脉冲剥离器",
                        SHORT_ISI_SPECS,
                    )
                    if p is None:
                        return
                    with _get_busy_cursor_ctx():
                        samples = controller.model.spike_samples[spike_ids]
                        sr = float(getattr(controller.model, "sample_rate", 40000.0) or 40000.0)
                        X = _extract_cluster_features(controller, cluster_ids, spike_ids)
                        if X is None:
                            X = np.zeros((len(spike_ids), 1), dtype=np.float64)
                        labels = _split_short_isi(samples, X, sr=sr, **p)
                        n_peeled = int(np.sum(labels == 1))
                        if n_peeled > 0:
                            _safe_split(controller, spike_ids, labels, tag)
                        else:
                            print(f"[{tag}] Clusters {cluster_ids}: 0.0% refractory violations (<{p['refr_ms']}ms).")
                except Exception as e:
                    print(f"[{tag}] Execution error: {e}")
                    traceback.print_exc()

            # --- Action 7: Robust Mahalanobis Outlier Stripping (Shortcut: 'x') ---
            @controller.supervisor.actions.add(shortcut="x", menu="Clustering", set_busy=False)
            def strip_mahalanobis_outliers():
                """Robust Ledoit-Wolf / MCD Mahalanobis Outlier Stripper (Full-Parameter Customizer)."""
                tag = "Mahalanobis"
                try:
                    cluster_ids, spike_ids = _prepare_selection(tag, min_spikes=20)
                    if spike_ids is None:
                        return
                    p = _prompt_engine_params(
                        gui,
                        "mahalanobis",
                        f"[{tag}] 参数设置",
                        f"已选簇 {cluster_ids}（共 {len(spike_ids):,} spikes）| 稳健马氏距离外围光晕离群点剥离",
                        MAHALANOBIS_SPECS,
                    )
                    if p is None:
                        return
                    with _get_busy_cursor_ctx():
                        X = _extract_cluster_features(controller, cluster_ids, spike_ids)
                        if X is None:
                            print(f"[{tag}] Clusters {cluster_ids}: Features unavailable.")
                            return
                        labels = _robust_mahalanobis_strip(X, **p)
                        _safe_split(controller, spike_ids, labels, tag)
                except Exception as e:
                    print(f"[{tag}] Execution error: {e}")
                    traceback.print_exc()

            # --- Action 8: Bayesian GMM Model Selection Split (Shortcut: 'b') ---
            @controller.supervisor.actions.add(shortcut="b", menu="Clustering", set_busy=False)
            def split_bic_gmm():
                """Bayesian Information Criterion (BIC) GMM Split (Full-Parameter Customizer)."""
                tag = "BIC-GMM"
                try:
                    cluster_ids, spike_ids = _prepare_selection(tag, min_spikes=25)
                    if spike_ids is None:
                        return
                    p = _prompt_engine_params(
                        gui,
                        "bic_gmm",
                        f"[{tag}] 参数设置",
                        f"已选簇 {cluster_ids}（共 {len(spike_ids):,} spikes）| 贝叶斯信息准则 (BIC) 高斯混合模型择优切分",
                        BIC_GMM_SPECS,
                    )
                    if p is None:
                        return
                    with _get_busy_cursor_ctx():
                        X = _extract_cluster_features(controller, cluster_ids, spike_ids)
                        if X is None:
                            print(f"[{tag}] Clusters {cluster_ids}: Features unavailable.")
                            return
                        labels, split_favored = _bic_gmm_split(X, **p)
                        if split_favored:
                            _safe_split(controller, spike_ids, labels, tag)
                        else:
                            print(f"[{tag}] Clusters {cluster_ids}: 1 component confirmed (anti-over-split).")
                except Exception as e:
                    print(f"[{tag}] Execution error: {e}")
                    traceback.print_exc()

            # --- Action 9: Official MountainSort 5 ISO-SPLIT 6 (Shortcut: 'y') ---
            @controller.supervisor.actions.add(shortcut="y", menu="Clustering", set_busy=False)
            def split_isosplit():
                """Official MountainSort 5 ISO-SPLIT 6 Dip-Test Split (Full-Parameter Customizer)."""
                tag = "IsoSplit6"
                try:
                    cluster_ids, spike_ids = _prepare_selection(tag, min_spikes=25)
                    if spike_ids is None:
                        return
                    p = _prompt_engine_params(
                        gui,
                        "isosplit6",
                        f"[{tag}] 参数设置",
                        f"已选簇 {cluster_ids}（共 {len(spike_ids):,} spikes）| 官方 MountainSort 5 ISO-SPLIT 6 单峰检验拆分",
                        ISOSPLIT_SPECS,
                    )
                    if p is None:
                        return
                    with _get_busy_cursor_ctx():
                        X = _extract_cluster_features(controller, cluster_ids, spike_ids)
                        if X is None:
                            print(f"[{tag}] Clusters {cluster_ids}: Features unavailable.")
                            return
                        labels = _isosplit_sensitive(X, **p)
                        _safe_split(controller, spike_ids, labels, tag)
                except Exception as e:
                    print(f"[{tag}] Execution error: {e}")
                    traceback.print_exc()


# =============================================================================
# In-Vivo Physiological Quality Metrics Plugin (Zero Duplication)
# =============================================================================
class InVivoTetrodeMetricsPlugin(IPlugin):
    """Adds dynamic biophysical ClusterView columns: `isi_viol`, `t2p_ms`, `burst_idx`, `cell_type`."""

    def attach_to_controller(self, controller):
        def isi_viol(cluster_id):
            try:
                spk_ids = _get_live_spike_ids(controller, cluster_id)
                if len(spk_ids) < 2:
                    return 0.0
                samples = controller.model.spike_samples[spk_ids]
                sr = float(getattr(controller.model, "sample_rate", 40000.0) or 40000.0)
                return _compute_isi_viol(samples, sr=sr, refr_ms=1.5)
            except Exception:
                return 0.0

        def t2p_ms(cluster_id):
            try:
                mw = controller._get_mean_waveforms(cluster_id)
                data = getattr(mw, "data", None) if mw is not None else None
                if data is None or data.ndim != 3 or data.shape[0] == 0 or data.shape[1] < 3 or data.shape[2] == 0:
                    return 0.0
                wfs = np.nan_to_num(data[0], nan=0.0)
                best_ch = int(np.argmax(np.ptp(wfs, axis=0)))
                sr = float(getattr(controller.model, "sample_rate", 40000.0) or 40000.0)
                return _compute_t2p_ms(wfs[:, best_ch], sr=sr)
            except Exception:
                return 0.0

        def burst_idx(cluster_id):
            try:
                spk_ids = _get_live_spike_ids(controller, cluster_id)
                if len(spk_ids) < 10:
                    return 0.0
                samples = controller.model.spike_samples[spk_ids]
                sr = float(getattr(controller.model, "sample_rate", 40000.0) or 40000.0)
                return _compute_burst_index(samples, sr=sr)
            except Exception:
                return 0.0

        def cell_type(cluster_id):
            try:
                if isi_viol(cluster_id) > 0.02:
                    return "MUA"
                fr = float(controller.get_mean_firing_rate(cluster_id))
                t2p = t2p_ms(cluster_id)
                if t2p >= 0.45 and fr < 10.0:
                    return "Pyr"
                if 0.0 < t2p < 0.38:
                    return "Int"
                return "SUA"
            except Exception:
                return "SUA"

        controller.cluster_metrics["isi_viol"] = controller.context.memcache(isi_viol)
        controller.cluster_metrics["t2p_ms"] = controller.context.memcache(t2p_ms)
        controller.cluster_metrics["burst_idx"] = controller.context.memcache(burst_idx)
        controller.cluster_metrics["cell_type"] = controller.context.memcache(cell_type)
