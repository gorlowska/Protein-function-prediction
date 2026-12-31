"""Reading FASTA files and encoding protein sequences for the models."""
import numpy as np
import skbio
import torch

from config import BATCH_SIZE, MAX_LEN

# 20 standard amino acids + X (unknown / non-standard) + PAD (padding) = 22
AMINO_ACIDS = "ACDEFGHIKLMNPQRSTVWY"
X_INDEX = 20
PAD_INDEX = 21
N = 22            # amino-acid vocabulary size
D = MAX_LEN       # default maximum sequence length

# Byte value -> token index; every character that is not a standard amino acid becomes X.
_LOOKUP = np.full(256, X_INDEX, dtype=np.int64)
for _i, _aa in enumerate(AMINO_ACIDS):
    _LOOKUP[ord(_aa)] = _i


def read_fasta(path):
    """Return a list of (protein ID, sequence) pairs read with skbio.io.read()."""
    return [(record.metadata["id"], str(record))
            for record in skbio.io.read(str(path), format="fasta")]


def batches(proteins, batch_size=BATCH_SIZE):
    """Yield consecutive slices of `proteins` with at most `batch_size` items."""
    for start in range(0, len(proteins), batch_size):
        yield proteins[start:start + batch_size]


def tokenize(sequences, max_len=D):
    """Token indices (B, max_len) and mask (B, max_len).

    Sequences longer than max_len are truncated, shorter ones padded with PAD.
    The mask is True for real residues and False for padding. Models that use
    an embedding layer can take these indices directly instead of one-hot input.
    """
    tokens = np.full((len(sequences), max_len), PAD_INDEX, dtype=np.int64)
    for i, sequence in enumerate(sequences):
        codes = np.frombuffer(sequence[:max_len].encode("ascii", "replace"), dtype=np.uint8)
        tokens[i, :len(codes)] = _LOOKUP[codes]
    tokens = torch.from_numpy(tokens)
    return tokens, tokens != PAD_INDEX


def encode(sequences, max_len=D):
    """One-hot tensor x (B, N, max_len) and mask (B, max_len)."""
    tokens, mask = tokenize(sequences, max_len)
    x = torch.nn.functional.one_hot(tokens, N).permute(0, 2, 1).float()
    return x, mask


# Quick test when this file is run directly
if __name__ == "__main__":
    from config import SPLITS_DIR
    proteins = read_fasta(SPLITS_DIR / "test.fasta")
    print("Number of proteins:", len(proteins))
    print("First protein:", proteins[0][0], proteins[0][1][:30], "...")

    x, mask = encode(["ACDXU", "M" * 2000])
    print("x shape:", x.shape)
    print("mask shape:", mask.shape)
    print("Valid residues per sequence:", mask.sum(dim=1))
