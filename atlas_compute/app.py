"""Browser-accessible processing for bounded, user-selected genomic datasets."""
import gzip
import io
import shutil
import tempfile
from pathlib import Path
import numpy as np
import pandas as pd
import streamlit as st
from scipy import sparse
from scipy.io import mmread
from methods import normalize_counts, contrast, embedding, hicexplorer_block

st.set_page_config(page_title="Drosophila TE Atlas · Processing", layout="wide")
st.title("Atlas processing")
st.caption("Generate figure-ready tables from your own files. Open the public Figure studio to style and export them.")
mode = st.radio("Analysis", ["Signal tracks", "Hi-C contacts", "Single cells", "Bulk RNA"], horizontal=True)
st.link_button("Open Figure studio", "https://lubna-younas.github.io/Drosophila-TE-landscape/#studio")


def save(upload, folder, name):
    if upload is None:
        raise ValueError("Select the input file first.")
    path = Path(folder) / name
    upload.seek(0)
    with path.open("wb") as target:
        shutil.copyfileobj(upload, target)
    return str(path)


def result(df, method):
    st.dataframe(df.head(100), hide_index=True)
    st.caption(method)
    st.download_button("Download table", df.to_csv(sep="\t", index=False, na_rep=""), file_name="atlas_table.tsv", on_click="ignore")
    st.download_button("Download methods", method+"\n", file_name="atlas_methods.txt", on_click="ignore")


def uploaded_path(upload, slot):
    """Reuse an uploaded native file within the current session."""
    key = "native_file_" + slot
    saved = st.session_state.get(key)
    if saved is None or saved[0] != upload.file_id:
        folder = tempfile.TemporaryDirectory()
        path = save(upload, folder.name, "matrix")
        st.session_state[key] = (upload.file_id, folder, path)
    return st.session_state[key][2]


def select_region(label, lengths, key):
    names = list(lengths)
    preferred = next((name for name in ("chr2L", "2L", "chrX", "X") if name in lengths), names[0])
    chrom = st.selectbox(label + " chromosome", names, index=names.index(preferred), key=key+"_chrom")
    lim = int(lengths[chrom])
    a, b = st.columns(2)
    lo = a.number_input(label + " start (bp)", 0, lim-1, 0, key=f"{key}_{chrom}_lo")
    hi = b.number_input(label + " end (bp)", 1, lim, min(500000,lim), key=f"{key}_{chrom}_hi")
    if hi <= lo:
        raise ValueError("Each end coordinate must exceed its start.")
    return chrom, int(lo), int(hi)


try:
    if mode == "Signal tracks":
        import pyBigWig
        tracks = st.file_uploader("ATAC, ChIP or RNA bigWig tracks", type=["bw","bigwig"], accept_multiple_files=True)
        assembly = st.text_input("Shared assembly", "dm6")
        unit = st.text_input("Shared signal unit", "CPM")
        bins = st.number_input("Requested bins", 4, 1500, 100)
        statistic = st.selectbox("Per-bin signal", ["mean", "max", "min", "coverage"])
        if tracks:
            if len({t.name for t in tracks}) != len(tracks):
                raise ValueError("Track filenames must be distinct.")
            inputs = []
            lengths = None
            for i, t in enumerate(tracks):
                path = uploaded_path(t, f"signal_{i}")
                with pyBigWig.open(path) as bw:
                    contigs = bw.chroms()
                lengths = contigs if lengths is None else {
                    chrom: min(n, contigs[chrom]) for chrom, n in lengths.items() if chrom in contigs
                }
                with st.expander(t.name):
                    sample = st.text_input("Sample / library", Path(t.name).stem, key=f"sample_{t.file_id}")
                    tissue = st.text_input("Sample type / tissue", key=f"tissue_{t.file_id}")
                    stage = st.text_input("Developmental stage", key=f"stage_{t.file_id}")
                inputs.append((path, t.name, sample, tissue, stage))
            if not lengths:
                raise ValueError("The selected tracks have no shared chromosome names.")
            chrom, lo, hi = select_region("Signal", lengths, "signal_region")
            if st.button("Extract signals"):
                if not assembly.strip() or not unit.strip():
                    raise ValueError("Identify the shared assembly and signal units.")
                edges = np.linspace(lo, hi, min(bins, hi-lo)+1, dtype=int)
                records = []
                for path, name, sample, tissue, stage in inputs:
                    with pyBigWig.open(path) as bw:
                        for a, b in zip(edges, edges[1:]):
                            val = bw.stats(chrom, int(a), int(b), type=statistic, exact=True)[0]
                            records.append(((a+b)/2000, val, name, "covered fraction" if statistic == "coverage" else unit,
                                            assembly+"|"+chrom+"|midpoint_kb", chrom, sample, tissue, stage))
                frame = pd.DataFrame(records, columns=["midpoint_kb", "signal", "track", "unit", "coordinate_system",
                                                       "chromosome", "sample_id", "sample_type", "stage"])
                result(frame, f"Exact per-bin {statistic} across {assembly} {chrom}:{lo}-{hi} in {len(edges)-1} bins. "
                              "Missing coverage remains blank. Track units are user-declared.")
        else:
            st.info("Upload tracks to choose a shared chromosome and label each sample.")
    elif mode == "Hi-C contacts":
        import cooler
        f=st.file_uploader("Contact matrix (.cool, .mcool or HiCExplorer .h5)",type=["cool","mcool","h5"])
        if f is None:
            st.info("Upload a matrix to choose the chromosome and interval on each axis.")
        else:
            native_h5=f.name.lower().endswith(".h5")
            path=uploaded_path(f,"contacts")
            if native_h5:
                import tables
                with tables.open_file(path) as h5:
                    bins=h5.root.intervals
                    names=np.asarray(bins.chr_list[:]).astype(str)
                    lengths=pd.Series(bins.end_list[:],index=names).groupby(level=0,sort=False).max().to_dict()
                units="stored HiCExplorer values, source normalization preserved"
            else:
                uri=path
                if f.name.lower().endswith(".mcool"):
                    levels=cooler.fileops.list_coolers(path)
                    group=st.selectbox("Stored resolution",levels)
                    uri=path+"::"+group
                c=cooler.Cooler(uri)
                lengths=c.chromsizes.to_dict()
                has_weights="weight" in c.bins().columns
                balanced=st.checkbox("Use stored balancing weights",value=has_weights,disabled=not has_weights)
                units=f"bin size {c.binsize} bp, "+("stored weight balancing" if balanced else "raw binned counts")
            sample_id=st.text_input("Sample / library",Path(f.name).stem)
            sample_type=st.text_input("Sample type / tissue (if known)")
            stage=st.text_input("Developmental stage (if known)")
            horizontal,vertical=st.columns(2)
            with horizontal:rx=select_region("X axis",lengths,"contact_x")
            with vertical:ry=select_region("Y axis",lengths,"contact_y")
            if st.button("Extract contacts"):
                if native_h5:
                    x,y,mat=hicexplorer_block(path,rx,ry)
                else:
                    def axis_centres(region):
                        lo,hi=c.extent(region)
                        if not 1<=hi-lo<=500:raise ValueError("Select 1–500 bins per axis.")
                        bins=c.bins()[lo:hi]
                        return ((bins.start+bins.end)/2000).to_numpy()
                    x,y=axis_centres(rx),axis_centres(ry)
                    mat=c.matrix(balance=balanced).fetch(ry,rx)
                frame=pd.DataFrame({"chrom_x":rx[0],"chrom_y":ry[0],"bin_x_kb":np.tile(x,len(y)),
                                    "bin_y_kb":np.repeat(y,len(x)),"contact":mat.ravel(),"sample_id":sample_id,
                                    "sample_type":sample_type,"stage":stage})
                result(frame,f"{f.name} · X {rx} · Y {ry} · {units}")
    elif mode == "Single cells":
        import anndata as ad
        f=st.file_uploader("AnnData (.h5ad) or feature × cell Matrix Market (.mtx/.mtx.gz)",type=["h5ad","mtx","gz"])
        existing=st.checkbox("Use stored X_umap coordinates from AnnData",value=True)
        assay=st.radio("Assay",["RNA","ATAC"],horizontal=True)
        layer=st.text_input("AnnData count layer (blank uses X)")
        obs=st.text_input("Optional observation field for colour or labels")
        seed=st.number_input("Seed",0,2147483647,19)
        cap=st.number_input("Maximum sampled cells for a new embedding",50,12000,4000)
        dims=st.slider("Number of components",3,50,20)
        neighbors=st.slider("UMAP neighbours",3,80,15)
        md=st.slider("UMAP minimum distance",0.0,0.99,0.3)
        if st.button("Prepare embedding"):
            with tempfile.TemporaryDirectory() as folder:
                p=save(f,folder,"input")
                labels=None
                if f.name.lower().endswith(".h5ad"):
                    adata=ad.read_h5ad(p,backed="r")
                    try:
                        if obs and obs not in adata.obs:raise ValueError("Unknown observation field.")
                        idx=np.arange(adata.n_obs) if existing else np.sort(np.random.default_rng(seed).choice(adata.n_obs,min(cap,adata.n_obs),replace=False))
                        ids=np.asarray(adata.obs_names)[idx]
                        if obs:labels=adata.obs[obs].to_numpy()[idx]
                        if existing:
                            if "X_umap" not in adata.obsm:raise ValueError("No stored X_umap. Select a new embedding.")
                            coords=adata.obsm["X_umap"][idx,:2]
                        else:
                            matrix=adata.layers[layer] if layer else adata.X
                            coords=embedding(matrix[idx,:],assay,dims,neighbors,md,seed)
                    finally:adata.file.close()
                else:
                    if existing:raise ValueError("Disable stored coordinates to embed a Matrix Market count matrix.")
                    with (gzip.open(p,"rb") if f.name.lower().endswith(".gz") else open(p,"rb")) as source:
                        from scipy.io import mminfo
                        nr,nc,entries,fmt,*_=mminfo(source)
                        if fmt!="coordinate" or entries>12000000:raise ValueError("Use a sparse count matrix with up to 12 million entries, or supply a subset as AnnData.")
                        source.seek(0);matrix=sparse.csr_matrix(mmread(source).T)
                    idx=np.sort(np.random.default_rng(seed).choice(nc,min(cap,nc),replace=False));ids=idx+1
                    coords=embedding(matrix[idx,:],assay,dims,neighbors,md,seed)
                frame=pd.DataFrame({"cell":ids,"UMAP1":coords[:,0],"UMAP2":coords[:,1]})
                if labels is not None:frame[obs]=labels
            result(frame,f"{f.name}; {len(frame)} cells; "+("stored X_umap" if existing else f"{assay} count embedding, max cells {cap}, components {dims}, neighbours {neighbors}, minimum distance {md}, seed {seed}, layer {layer or 'X'}")+". Cell identities require external marker evidence.")
    else:
        counts=st.file_uploader("Count table (TSV, features × libraries, first column is feature ID)",type=["tsv","txt"])
        method=st.selectbox("Normalization",["CPM","Median ratio","Counts"])
        do_test=st.checkbox("Compare two independent groups")
        wanted_a=st.text_input("Group A libraries (comma separated)") if do_test else ""
        wanted_b=st.text_input("Group B libraries (comma separated)") if do_test else ""
        test=st.selectbox("Test on biological libraries",["Welch","Mann–Whitney"]) if do_test else ""
        adj=st.selectbox("Multiple testing correction",["fdr_bh","fdr_by","holm","bonferroni"]) if do_test else ""
        if st.button("Process counts"):
            if counts is None:raise ValueError("Upload counts first.")
            counts.seek(0);frame=pd.read_csv(counts,sep="\t",index_col=0)
            norm=normalize_counts(frame,method)
            if do_test:
                if method=="Counts":raise ValueError("Choose a library-size normalization before comparing groups.")
                A=[s.strip() for s in wanted_a.split(",") if s.strip()];B=[s.strip() for s in wanted_b.split(",") if s.strip()]
                if len(set(A))!=len(A) or len(set(B))!=len(B):raise ValueError("Each biological library can appear only once.")
                result(contrast(norm,A,B,test,adj),f"{counts.name}; {method}, {test}, {adj} across features with finite P; group A {A}, group B {B}. Welch tests log2(normalized+1); Mann–Whitney tests normalized values. Descriptive unpaired analysis.")
            else:result(norm.rename_axis("feature").reset_index().melt(id_vars="feature",var_name="library",value_name="value"),f"{counts.name}; {method} across complete libraries.")
except Exception as error:
    st.error(str(error))
