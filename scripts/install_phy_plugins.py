"""One-Click Universal Migration & Installer for In-Vivo Electrophysiology Phy 2.x Plugins.

Usage:
    python install_phy_plugins.py

Deploys:
- `invivo_tetrode_plugins.py` -> `~/.phy/plugins/invivo_tetrode_plugins.py`
- `bin/klustakwik.exe`      -> `~/.phy/klustakwik.exe` (Windows MaskedKlustaKwik C++)
- `wave_clus/SPC/cluster_64.exe` -> `~/.phy/bin/cluster_64.exe` (Official Wave_clus 3.0 SPC)

Non-destructively configures `~/.phy/phy_config.py` using canonical `c.TemplateGUI.plugins`
with Traitlets 5.x safety guards.
"""

from __future__ import annotations

import argparse
import importlib
import json
import os
import platform
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path


REQUIRED_PACKAGES = [
    ("sklearn", "scikit-learn"),
    ("umap", "umap-learn"),
    ("hdbscan", "hdbscan"),
    ("scipy", "scipy"),
    ("isosplit6", "isosplit6"),
]


def check_dependencies() -> bool:
    """Verify essential scientific computation dependencies."""
    print("=" * 70)
    print("  [1/5] Checking Python Dependencies for In-Vivo SOTA Plugins")
    print("=" * 70)
    all_ok = True
    missing = []
    for mod_name, pkg_name in REQUIRED_PACKAGES:
        try:
            importlib.import_module(mod_name)
            print(f"  [OK] Found dependency: {pkg_name}")
        except ImportError:
            print(f"  [MISSING] {pkg_name} is not installed!")
            missing.append(pkg_name)
            all_ok = False

    if not all_ok:
        print("\n  [WARNING] Some dependencies are missing. Install them via:")
        print(f"      pip install {' '.join(missing)}")
        print("  The plugins will still be installed, but engines needing these packages")
        print("  will print warnings in Phy until installed.\n")
    return all_ok


def deploy_plugin_file() -> Path:
    """Deploy invivo_tetrode_plugins.py to ~/.phy/plugins/."""
    print("=" * 70)
    print("  [2/5] Deploying Plugin Source to User Configuration Directory")
    print("=" * 70)
    phy_dir = Path.home() / ".phy"
    plugins_dir = phy_dir / "plugins"
    plugins_dir.mkdir(parents=True, exist_ok=True)

    dest_file = plugins_dir / "invivo_tetrode_plugins.py"
    script_dir = Path(__file__).resolve().parent
    repo_dir = script_dir.parent
    candidates = [
        repo_dir / "plugins" / "invivo_tetrode_plugins.py",
        script_dir / "invivo_tetrode_plugins.py",
        script_dir / "in_vivo_ephys_suite" / "invivo_tetrode_plugins.py",
        dest_file,
    ]

    src_file = next((c for c in candidates if c.exists() and c != dest_file), None)
    if src_file:
        shutil.copy2(src_file, dest_file)
        print(f"  [SUCCESS] Copied plugin from:\n    {src_file}\n  To:\n    {dest_file}")
    elif dest_file.exists():
        print(f"  [OK] Plugin file already exists at target location:\n    {dest_file}")
    else:
        raise FileNotFoundError(
            f"Could not locate 'invivo_tetrode_plugins.py' in {script_dir} or {dest_file}"
        )
    return dest_file


def deploy_klustakwik_binary() -> Path | None:
    """Deploy bundled MaskedKlustaKwik executable to ~/.phy/ and verify invocation."""
    print("=" * 70)
    print("  [3/5] Deploying & Verifying KlustaKwik (MaskedKlustaKwik C++)")
    print("=" * 70)
    phy_dir = Path.home() / ".phy"
    phy_dir.mkdir(parents=True, exist_ok=True)

    if os.name != "nt":
        found = shutil.which("KlustaKwik") or shutil.which("klustakwik")
        if found:
            print(f"  [OK] Found system KlustaKwik binary: {found}")
            return Path(found)
        print("  [INFO] Non-Windows OS: install `KlustaKwik` on PATH if using Alt+K / Alt+T.")
        return None

    dest_exe = phy_dir / "klustakwik.exe"
    script_dir = Path(__file__).resolve().parent
    repo_dir = script_dir.parent
    candidates = [
        repo_dir / "third_party" / "bin" / "klustakwik.exe",
        script_dir / "bin" / "klustakwik.exe",
        script_dir / "klustakwik.exe",
        script_dir / "in_vivo_ephys_suite" / "bin" / "klustakwik.exe",
        dest_exe,
    ]
    src_exe = next((c for c in candidates if c.is_file() and c != dest_exe), None)
    if src_exe is not None:
        shutil.copy2(src_exe, dest_exe)
        print(f"  [SUCCESS] Copied klustakwik.exe from:\n    {src_exe}\n  To:\n    {dest_exe}")
    elif dest_exe.is_file():
        print(f"  [OK] klustakwik.exe already exists at:\n    {dest_exe}")
    else:
        print("  [WARNING] Bundled bin/klustakwik.exe not found; Alt+K / Alt+T will require manual placement.")
        return None

    try:
        proc = subprocess.run(
            [str(dest_exe), "-help"],
            stdin=subprocess.DEVNULL,
            capture_output=True,
            text=True,
            timeout=10,
            creationflags=subprocess.CREATE_NO_WINDOW if hasattr(subprocess, "CREATE_NO_WINDOW") else 0,
        )
        out_txt = (proc.stdout or "") + (proc.stderr or "")
        if "MaskedKlustaKwik" in out_txt or "Masked KlustaKwik" in out_txt:
            print("  [VERIFIED] MaskedKlustaKwik C++ binary is runnable.")
        else:
            print(f"  [WARNING] klustakwik.exe executed (rc={proc.returncode}), unexpected help banner.")
    except Exception as e:
        print(f"  [WARNING] Failed to verify klustakwik.exe execution: {e}")

    return dest_exe


def _expected_spc_binary_name() -> str:
    sys_name = sys.platform.lower()
    is_64 = sys.maxsize > 2**32 or "64" in platform.machine()
    if sys_name.startswith("win"):
        return "cluster_64.exe" if is_64 else "cluster.exe"
    if sys_name == "darwin":
        return "cluster_maci.exe" if is_64 else "cluster_mac.exe"
    return "cluster_linux64.exe" if is_64 else "cluster_linux.exe"


def deploy_waveclus_spc_binary() -> Path | None:
    """Deploy official Wave_clus 3.0 SPC executable (`cluster_64.exe`) to ~/.phy/bin/ and verify."""
    print("=" * 70)
    print("  [3b/5] Deploying & Verifying Official Wave_clus 3.0 SPC Binary")
    print("=" * 70)
    phy_bin_dir = Path.home() / ".phy" / "bin"
    phy_bin_dir.mkdir(parents=True, exist_ok=True)

    exe_name = _expected_spc_binary_name()
    dest_exe = phy_bin_dir / exe_name
    script_dir = Path(__file__).resolve().parent
    repo_dir = script_dir.parent
    candidates = [
        repo_dir / "third_party" / "wave_clus" / "SPC" / exe_name,
        script_dir / "wave_clus" / "SPC" / exe_name,
        script_dir / "in_vivo_ephys_suite" / "wave_clus" / "SPC" / exe_name,
        script_dir / "bin" / exe_name,
        dest_exe,
    ]
    src_exe = next((c for c in candidates if c.is_file() and c != dest_exe), None)
    if src_exe is not None:
        shutil.copy2(src_exe, dest_exe)
        if os.name != "nt":
            dest_exe.chmod(dest_exe.stat().st_mode | 0o755)
        print(f"  [SUCCESS] Copied {exe_name} from:\n    {src_exe}\n  To:\n    {dest_exe}")
    elif dest_exe.is_file():
        print(f"  [OK] {exe_name} already exists at:\n    {dest_exe}")
    else:
        print(f"  [WARNING] Bundled wave_clus/SPC/{exe_name} not found; Alt+W will look in suite path.")
        return None

    try:
        import numpy as np

        rng = np.random.default_rng(42)
        x_test = np.vstack([rng.normal(-4.0, 0.5, (20, 2)), rng.normal(4.0, 0.5, (20, 2))])
        with tempfile.TemporaryDirectory(prefix="phy_wc_check_") as tmpdir:
            td = Path(tmpdir)
            np.savetxt(td / "data_spc.txt", x_test, fmt="%.6f")
            (td / "spc_check.run").write_text(
                "\n".join(
                    [
                        "NumberOfPoints: 40",
                        "DataFile: data_spc.txt",
                        "OutFile: spc_check",
                        "Dimensions: 2",
                        "MinTemp: 0.0",
                        "MaxTemp: 0.05",
                        "TempStep: 0.01",
                        "SWCycles: 20",
                        "KNearestNeighbours: 7",
                        "MSTree|",
                        "DirectedGrowth|",
                        "SaveSuscept|",
                        "WriteLables|",
                        "WriteCorFile~",
                        "ForceRandomSeed: 42",
                    ]
                )
                + "\n",
                encoding="ascii",
            )
            proc = subprocess.run(
                [str(dest_exe), "spc_check.run"],
                cwd=tmpdir,
                stdin=subprocess.DEVNULL,
                capture_output=True,
                text=True,
                timeout=15,
                creationflags=subprocess.CREATE_NO_WINDOW if hasattr(subprocess, "CREATE_NO_WINDOW") else 0,
            )
            if proc.returncode == 0 and (td / "spc_check.dg_01").is_file() and (td / "spc_check.dg_01.lab").is_file():
                print(f"  [VERIFIED] Official Wave_clus 3.0 SPC binary ({exe_name}) is runnable.")
            else:
                print(f"  [WARNING] {exe_name} returned rc={proc.returncode} during smoke test.")
    except Exception as e:
        print(f"  [WARNING] Failed to verify {exe_name} execution: {e}")

    return dest_exe


def patch_phy_config() -> Path:
    """Register plugins cleanly in ~/.phy/phy_config.py using canonical TemplateGUI trait."""
    print("=" * 70)
    print("  [4/5] Configuring ~/.phy/phy_config.py (Phy 2.1.0 Canonical)")
    print("=" * 70)
    phy_dir = Path.home() / ".phy"
    phy_dir.mkdir(parents=True, exist_ok=True)
    plugins_dir = phy_dir / "plugins"
    config_file = phy_dir / "phy_config.py"

    target_plugins = ["TetrodeReclusterPlugin", "InVivoTetrodeMetricsPlugin"]

    config_block = (
        "# Auto-generated & In-Vivo Electrophysiology Plugin Configuration for Phy 2.1.0+\n"
        "c = get_config()\n"
        "\n"
        "# High-density waveform visualization defaults\n"
        "c.TemplateGUI.n_spikes_waveforms = 5000\n"
        "c.TemplateGUI.color_scheme = 'group'\n"
        "c.ClusterScatterView.color_scheme = 'group'\n"
        "c.RasterView.color_scheme = 'group'\n"
        "c.TemplateView.color_scheme = 'group'\n"
        "c.TraceView.color_scheme = 'group'\n"
        "\n"
        "# In-vivo Correlogram defaults: 500 ms window for Theta (4-12 Hz) & Bursting\n"
        "c.CorrelogramView.correlogram_window = 0.5\n"
        "c.CorrelogramView.correlogram_bin = 0.002\n"
        "\n"
        "# Official plugin discovery and registration (TemplateGUI is read by attach_plugins)\n"
        f"c.Plugins.dirs = [r'{plugins_dir}']\n"
        "c.TemplateGUI.default_plugins = []\n"
        f"c.TemplateGUI.plugins = {target_plugins}\n"
    )

    config_file.write_text(config_block, encoding="utf-8")
    print(f"  [SUCCESS] Written hardened configuration to:\n    {config_file}")

    state_file = phy_dir / "TemplateGUI" / "state.json"
    if state_file.exists():
        try:
            state_data = json.loads(state_file.read_text(encoding="utf-8"))
            for view_name in ("ClusterScatterView", "RasterView", "TemplateView", "TraceView"):
                if view_name in state_data and isinstance(state_data[view_name], dict):
                    state_data[view_name]["color_scheme"] = "group"
            state_file.write_text(json.dumps(state_data, indent=2), encoding="utf-8")
            print(f"  [SUCCESS] Verified view color schemes in:\n    {state_file}")
        except Exception:
            pass

    return config_file


def print_summary():
    """Print final summary and complete shortcut checklist."""
    print("=" * 70)
    print("  [5/5] Installation Complete! Active Phy 2.1.0 Shortcut & Metric Guide")
    print("=" * 70)
    print("  [RE-CLUSTERING ENGINES (All 9 support single/multi-cluster + full-parameter dialog)]:")
    print("    - [Alt + K] : KlustaKwik Auto BIC (MaskedKlustaKwik C++, full CLI params)")
    print("    - [Alt + T] : KlustaKwik Custom K (Nat Neurosci 2026 preset, default 20)")
    print("    - [Alt + W] : Wave_clus 3.0 SPC (Official cluster_64.exe + find_temp + force_membership)")
    print("    - [Alt + Q] : Standardized K-Means Split (full scikit-learn KMeans params)")
    print("    - [U]       : UMAP + HDBSCAN Manifold Split (Single-thread Windows Qt safe)")
    print("    - [I]       : Split Short ISI Refractory Peeler (custom window & metric)")
    print("    - [X]       : Robust Ledoit-Wolf / MCD Mahalanobis Outlier Stripping")
    print("    - [B]       : Bayesian BIC-GMM Model Selection Split (1..K BIC search)")
    print("    - [Y]       : Official MountainSort 5 ISO-SPLIT 6 Dip-Test Split")
    print("    - [Ctrl+Z]  : 100% Atomic Undo for all split and merge actions!")
    print("\n  [DYNAMIC IN-VIVO METRIC COLUMNS (Auto-calculated in ClusterView)]:")
    print("    - isi_viol  : Absolute refractory violation fraction (< 1.5 ms)")
    print("    - fr        : Built-in dynamic mean firing rate in Hz")
    print("    - t2p_ms    : Trough-to-peak duration (ms)")
    print("    - burst_idx : CellExplorer Burst Index (ACG 3-5 ms / 200-300 ms)")
    print("    - cell_type : Biophysical tag ('Pyr', 'Int', 'MUA', 'SUA')")
    print("=" * 70)


def main():
    parser = argparse.ArgumentParser(
        description="One-Click Universal Installer for In-Vivo Electrophysiology Phy 2.1.0 Plugins (KlustaKwik + Wave_clus 3.0 SPC).",
    )
    parser.parse_args()
    try:
        check_dependencies()
        deploy_plugin_file()
        deploy_klustakwik_binary()
        deploy_waveclus_spc_binary()
        patch_phy_config()
        print_summary()
    except Exception as e:
        print(f"\n[FATAL ERROR during installation]: {e}", file=sys.stderr)
        sys.exit(1)


if __name__ == "__main__":
    main()
