"""Models: one per ontology, each mapping (x, mask) -> scores (B, P).

To add a real architecture, write an nn.Module with the same interface
(constructor takes `n_terms`, forward takes `x` (B, N, D) and `mask` (B, D))
and register it in MODELS; predict.py then selects it with --model <name>.
"""
import torch
from torch import nn


class DummyGOModel(nn.Module):
    """Dummy model for one GO ontology.

    Input:  x    (B, N, D) - one-hot encoded sequences
            mask (B, D)    - True for valid residues, False for padding
    Output: scores (B, P)  - random scores in [0, 1], P = number of GO terms
    """

    def __init__(self, n_terms):
        super().__init__()
        self.n_terms = n_terms

    def forward(self, x, mask):
        # Content and mask are ignored on purpose; a real model would use the
        # mask to exclude padding (e.g. masked mean pooling over positions).
        return torch.rand(x.shape[0], self.n_terms, device=x.device)


MODELS = {"dummy": DummyGOModel}


def build_model(name, n_terms, **kwargs):
    """Create the model registered under `name` with `n_terms` outputs."""
    if name not in MODELS:
        raise ValueError(f"Unknown model {name!r}; available: {sorted(MODELS)}")
    return MODELS[name](n_terms=n_terms, **kwargs)


# Quick test when this file is run directly
if __name__ == "__main__":
    model = build_model("dummy", n_terms=438)
    x = torch.zeros(32, 22, 1024)
    mask = torch.ones(32, 1024, dtype=torch.bool)
    scores = model(x, mask)
    print("Output shape:", scores.shape)
    print("Min / max score:", scores.min().item(), scores.max().item())
