"""Memory-lean drop-in for ``netcoloc.netprop`` on dense interactomes.

Computes ``H = (1 - alpha) (I - alpha A D^-1)^-1`` from a sparse adjacency in
float32.
"""

import numpy as np
import scipy.linalg
import scipy.sparse as sp


def normalized_adjacency(A):
    """``A D^-1`` as CSR - column j divided by the degree of node j.

    This is the transpose of NetColoc's ``w_prime``, which it transposes before
    inverting, so building it in this orientation skips a copy.
    """
    deg = np.asarray(A.sum(axis=1)).ravel()
    if (deg == 0).any():
        raise ValueError("graph has degree-zero nodes; restrict to the "
                         "largest connected component first")
    return A.multiply(sp.csr_matrix(1.0 / deg)).tocsr()


def individual_heats_matrix(A, alpha=0.5, dtype=np.float32, verbose=True):
    """Pre-computed heat contribution of every gene to every other gene.

    Column ``j`` is the propagated heat from seeding gene ``j``.
    """
    assert 1 >= alpha >= 0, "Alpha must be between 0 and 1"
    n = A.shape[0]
    if verbose:
        print(f"densifying {n}x{n} to {dtype().itemsize * n * n / 2**30:.2f} GB "
              f"({np.dtype(dtype).name})")

    M = normalized_adjacency(A).toarray().astype(dtype, copy=False)
    M *= -alpha
    M[np.diag_indices(n)] += 1.0          # I - alpha * A D^-1, built in place

    if verbose:
        print("inverting...")
    H = scipy.linalg.inv(M, overwrite_a=True)
    H *= (1.0 - alpha)
    return H


def propagate(H, node_index, seed_genes):
    """Mean heat over the seed columns of ``H``, with ``{symbol: row}`` as the index."""
    cols = [node_index[g] for g in seed_genes if g in node_index]
    if not cols:
        raise ValueError("no seed genes found in the interactome")
    return H[:, cols].mean(axis=1)

