"""blindspot-bridge: Lightweight 2-bit comparative genomics & regulatory annotation bridge."""

from .bridge import extract_encode_region, run_bridge, score_bed_file, sieve_and_score
from .sieve import sieve_fastas

__all__ = [
    "extract_encode_region",
    "run_bridge",
    "score_bed_file",
    "sieve_and_score",
    "sieve_fastas",
]
__version__ = "0.2.0"
