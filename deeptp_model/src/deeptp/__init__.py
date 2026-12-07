"""DeepTP toxin-peptide classifier.

The top-level package intentionally avoids importing PyTorch so that dataset
auditing and split preparation can run in a lightweight Python environment.
"""

from .constants import AMINO_ACIDS, MAX_LENGTH

__all__ = ["AMINO_ACIDS", "MAX_LENGTH"]
