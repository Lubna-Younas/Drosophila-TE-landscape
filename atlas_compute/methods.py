"""Numerical transformations shared by the online processing panels."""
import numpy as np
import pandas as pd
from scipy import sparse, stats
from sklearn.decomposition import TruncatedSVD, PCA
from statsmodels.stats.multitest import multipletests


def normalize_counts(table, method):
    if table.columns.has_duplicates or table.index.has_duplicates:
        raise ValueError("Feature and library identifiers must be unique.")
    raw = table.astype(float)
    if not np.isfinite(raw.values).all() or (raw.values < 0).any():
        raise ValueError("Supply finite nonnegative counts.")
    if (raw.sum(axis=0) == 0).any():
        raise ValueError("Each library must contain counts.")
    if method == "Counts":
        return raw
    if method == "CPM":
        return raw.div(raw.sum(axis=0), axis=1) * 1e6
    positive = raw.loc[(raw > 0).all(axis=1)]
    if positive.empty:
        raise ValueError("Median-ratio normalization requires features positive in every library.")
    gm = np.exp(np.log(positive).mean(axis=1))
    factors = positive.div(gm, axis=0).median()
    return raw.div(factors, axis=1)


def contrast(counts, group_a, group_b, test, adjust):
    if len(set(group_a)) < 3 or len(set(group_b)) < 3 or set(group_a) & set(group_b):
        raise ValueError("Use at least three distinct independent biological libraries per group with no overlap.")
    a = counts[group_a].to_numpy()
    b = counts[group_b].to_numpy()
    if test == "Welch":
        with np.errstate(divide="ignore", invalid="ignore"):
            p = stats.ttest_ind(np.log2(b + 1), np.log2(a + 1), axis=1, equal_var=False).pvalue
        p[(a.var(axis=1) == 0) & (b.var(axis=1) == 0)] = np.nan
    else:
        p = stats.mannwhitneyu(b, a, axis=1, alternative="two-sided", method="asymptotic").pvalue
    q = np.full(len(p), np.nan)
    valid = np.isfinite(p)
    if valid.any():
        q[valid] = multipletests(p[valid], method=adjust)[1]
    return pd.DataFrame({"feature":counts.index, "mean_A":a.mean(1), "mean_B":b.mean(1),
                         "log2FC_B_over_A":np.log2((b.mean(1)+1)/(a.mean(1)+1)), "p":p, "q":q})


def embedding(matrix, assay, dimensions, neighbors, min_dist, seed):
    from umap import UMAP
    mat = sparse.csr_matrix(matrix, dtype=np.float64)
    mat.eliminate_zeros()
    if not np.isfinite(mat.data).all() or (mat.data < 0).any():
        raise ValueError("Compute an embedding from nonnegative, finite raw counts.")
    if not np.allclose(mat.data, np.round(mat.data)):
        raise ValueError("Choose a raw count matrix for this workflow.")
    sums = np.asarray(mat.sum(1)).ravel()
    if (sums == 0).any():
        raise ValueError("Filter empty cells before computing an embedding.")
    if min(mat.shape) < 4:
        raise ValueError("At least four cells and four features are needed.")
    if neighbors >= mat.shape[0]:
        raise ValueError("Choose fewer neighbours than cells.")
    mat = sparse.diags(1/sums) @ mat
    if assay == "RNA":
        mat.data = np.log1p(mat.data * 10000)
        var = np.asarray(mat.power(2).mean(0) - np.square(mat.mean(0))).ravel()
        idx = np.argsort(var)[-min(2000, (var > 0).sum()):]
        if (var > 0).sum() < 3:
            raise ValueError("Too few features vary among cells.")
        dims = min(dimensions, min(mat.shape[0], len(idx))-1)
        reduced = PCA(n_components=dims, svd_solver="randomized", random_state=seed).fit_transform(mat[:,idx].toarray())
    else:
        idf = np.log1p(mat.shape[0] / np.maximum(1, mat.getnnz(axis=0)))
        tfidf = mat.multiply(idf).tocsr()
        dims = min(dimensions+1, min(tfidf.shape)-1)
        reduced = TruncatedSVD(n_components=dims, random_state=seed).fit_transform(tfidf)[:,1:]
    return UMAP(n_neighbors=neighbors, min_dist=min_dist, random_state=seed,
                n_jobs=1, init="random").fit_transform(reduced)


def _hic_bins(names, starts, ends, region):
    chrom, lo, hi = region
    idx = np.flatnonzero((names == chrom) & (ends > lo) & (starts < hi))
    if lo < 0 or hi <= lo or not len(idx) or len(idx) > 500:
        raise ValueError("Choose 1–500 stored bins on each axis.")
    if np.any(np.diff(idx) != 1):
        raise ValueError("The region spans non-contiguous bin indices.")
    return idx


def _csr_region(matrix, rows, cols, shape):
    ptr = matrix.indptr[int(rows[0]):int(rows[-1])+2].astype(np.int64)
    first, last = int(ptr[0]), int(ptr[-1])
    if last-first > 12000000:
        raise ValueError("Select a smaller interval.")
    slab = sparse.csr_matrix((matrix.data[first:last], matrix.indices[first:last], ptr-first),
                             shape=(len(rows), shape[1]))
    return slab[:,int(cols[0]):int(cols[-1])+1].toarray().astype(float)


def hicexplorer_block(path, region_x, region_y):
    """Return horizontal and vertical bin centres (kb), then contacts indexed [y, x]."""
    import tables
    with tables.open_file(path) as h5:
        intervals = h5.root.intervals
        names = np.asarray(intervals.chr_list[:]).astype(str)
        starts, ends = intervals.start_list[:], intervals.end_list[:]
        x = _hic_bins(names, starts, ends, region_x)
        y = _hic_bins(names, starts, ends, region_y)
        matrix = h5.root.matrix
        shape = tuple(matrix.shape[:])
        if shape != (len(names), len(names)):
            raise ValueError("Stored bin and matrix dimensions disagree.")
        block = _csr_region(matrix, y, x, shape)
        reverse = block.T if np.array_equal(x, y) else _csr_region(matrix, x, y, shape).T
        block = np.where(block == 0, reverse, block)
        if hasattr(h5.root, "nan_bins"):
            masked = np.asarray(h5.root.nan_bins[:]).ravel()
            block[np.isin(y, masked), :] = np.nan
            block[:, np.isin(x, masked)] = np.nan
        centres = (starts + ends) / 2000
        return centres[x], centres[y], block


def hicexplorer_region(path, chrom, lo, hi):
    region = (chrom, lo, hi)
    x, _, block = hicexplorer_block(path, region, region)
    return x, block
