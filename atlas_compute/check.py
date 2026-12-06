"""Small regression checks for region binning, count normalization and shipped data."""
import csv
import gzip
import json
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd
import tables
from scipy import sparse
from methods import contrast, embedding, hicexplorer_region, normalize_counts


def main():
    directory = Path(__file__).resolve().parents[1] / "docs" / "atlas" / "data"
    studies = json.loads((directory / "catalogue.json").read_text())
    examples = json.loads((directory / "examples.json").read_text())
    inventory = json.loads((directory / "inventory.json").read_text())
    assert len({s["id"] for s in studies}) == len(studies)
    assert {"ChIP-seq","ATAC-seq","scATAC-seq","scRNA-seq","Hi-C","Bulk RNA-seq","TE annotation"} == {s["assay"] for s in examples}
    for example in examples:
        with (directory / (example["key"] + ".tsv")).open() as fp:
            r = next(csv.DictReader(fp, delimiter="\t"))
            assert example["x"] in r and example["y"] in r
    with gzip.open(directory / "public_runs.tsv.gz", "rt") as fp:
        rows = list(csv.DictReader(fp,delimiter="\t"))
    assert inventory["publicRuns"] == len({r["run"] for r in rows})
    counts = pd.DataFrame([[2,3,4,8,7,9],[7,8,9,16,19,21]], columns=list("abcdef"))
    cpm = normalize_counts(counts, "CPM")
    assert np.allclose(cpm.sum(), 1e6)
    res = contrast(cpm,list("abc"),list("def"),"Welch","fdr_bh")
    assert ((res.q >= res.p) & (res.q <= 1)).all()
    with tempfile.TemporaryDirectory() as temp:
        path = str(Path(temp) / "track.h5")
        mat = sparse.csr_matrix([[2.,3.,1.],[0,2,4],[0,0,1]])
        with tables.open_file(path,"w") as f:
            m=f.create_group("/","matrix")
            for key,arr in [("shape",mat.shape),("data",mat.data),("indptr",mat.indptr),("indices",mat.indices)]:
                f.create_array(m,key,np.array(arr))
            bins=f.create_group("/","intervals")
            for key,arr in [("chr_list",[b"X"]*3),("start_list",[0,10,20]),("end_list",[10,20,30])]:
                f.create_array(bins,key,np.array(arr))
        x,z=hicexplorer_region(path,"X",10,30)
        assert np.allclose(z,[[2,4],[4,1]]) and np.allclose(x,[.015,.025])
    matrix = sparse.csr_matrix(np.random.default_rng(16).poisson(1.5,(30,20)))
    for assay in ["RNA","ATAC"]:
        coords=embedding(matrix,assay,5,7,.3,19)
        assert coords.shape==(30,2) and np.isfinite(coords).all()
    print("Catalogue, count normalization, contrasts, Hi-C extraction and both embedding paths passed.")


if __name__ == "__main__":
    main()
