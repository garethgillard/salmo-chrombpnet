"""Stand-in for pybedtools, which the ChromBPNet image lacks. variant-scorer's utils/io.py imports it at the top, but
scoring (variant_scoring.py, variant_scoring.per_chrom.py) never uses it; only variant_annotation.py does. Any use
raises, so nothing can silently depend on it. On PYTHONPATH only for variant-scorer (scripts/04_vt_score.sbatch)."""


def __getattr__(name):
    raise ImportError(f"pybedtools is not in the ChromBPNet image (pybedtools.{name} was used); see scripts/pyshim")
