"""Official SpikeInterface SortingAnalyzer postprocessing and physiological QC."""

from .analyzer import PostprocessResult, run_postprocessing

__all__ = ["PostprocessResult", "run_postprocessing"]
