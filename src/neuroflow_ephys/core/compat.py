"""Scoped compatibility guards for SpikeInterface>=0.105 on NumPy 1.x."""

from __future__ import annotations

import contextlib
from typing import Iterator

import numpy as np
import spikeinterface.full as si
from spikeinterface.core.base import minimum_spike_dtype
from spikeinterface.core.npzsortingextractor import NpzSortingExtractor


@contextlib.contextmanager
def si_numpy1_from_samples_compat() -> Iterator[None]:
    """Guard SpikeInterface>=0.105 (`np.argsort(..., stable=True)`) on NumPy 1.x without global patching."""
    if tuple(int(x) for x in np.__version__.split(".")[:2]) >= (2, 0):
        yield
        return

    orig_fn = si.NumpySorting.from_samples_and_labels

    @classmethod
    def _compat(cls, samples_list, labels_list, sampling_frequency, unit_ids=None):
        try:
            return orig_fn(samples_list, labels_list, sampling_frequency, unit_ids=unit_ids)
        except TypeError as exc:
            if "stable" not in str(exc):
                raise
            if not isinstance(samples_list, list):
                samples_list = [samples_list]
                labels_list = [labels_list]
            if unit_ids is None:
                all_u = [np.unique(lbl) for lbl in labels_list if len(lbl) > 0]
                unit_ids = np.unique(np.concatenate(all_u)) if all_u else np.array([], dtype=np.int64)
            else:
                unit_ids = np.asarray(unit_ids)
            unit_to_idx = {u: i for i, u in enumerate(unit_ids)}
            segs = []
            for seg_i, (s_arr, l_arr) in enumerate(zip(samples_list, labels_list)):
                s_arr = np.asarray(s_arr, dtype=np.int64)
                l_arr = np.asarray(l_arr)
                order = np.argsort(s_arr, kind="stable")
                s_arr, l_arr = s_arr[order], l_arr[order]
                sv = np.zeros(len(s_arr), dtype=minimum_spike_dtype)
                sv["sample_index"] = s_arr
                sv["unit_index"] = (
                    np.array([unit_to_idx[u] for u in l_arr], dtype=np.int64)
                    if len(l_arr)
                    else np.array([], dtype=np.int64)
                )
                sv["segment_index"] = seg_i
                segs.append(sv)
            spikes_vec = np.concatenate(segs) if segs else np.zeros(0, dtype=minimum_spike_dtype)
            return cls(spikes_vec, sampling_frequency, unit_ids)

    si.NumpySorting.from_samples_and_labels = _compat
    orig_cache_sv = si.BaseSorting._compute_and_cache_spike_vector
    orig_argsort = np.argsort

    def _wrap_argsort(fn):
        def _wrapped(*args, **kwargs):
            try:
                return fn(*args, **kwargs)
            except TypeError as exc:
                if "stable" not in str(exc):
                    raise

                def _argsort_compat(a, axis=-1, kind=None, order=None, *, stable=None):
                    if stable is not None:
                        kind = "stable" if stable else kind
                    return orig_argsort(a, axis=axis, kind=kind, order=order)

                np.argsort = _argsort_compat
                try:
                    return fn(*args, **kwargs)
                finally:
                    np.argsort = orig_argsort

        return _wrapped

    si.BaseSorting._compute_and_cache_spike_vector = _wrap_argsort(orig_cache_sv)
    orig_npz_write = NpzSortingExtractor.write_sorting
    NpzSortingExtractor.write_sorting = staticmethod(_wrap_argsort(orig_npz_write))
    try:
        yield
    finally:
        si.NumpySorting.from_samples_and_labels = orig_fn
        si.BaseSorting._compute_and_cache_spike_vector = orig_cache_sv
        NpzSortingExtractor.write_sorting = orig_npz_write
