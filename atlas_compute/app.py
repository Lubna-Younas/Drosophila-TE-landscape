"""Browser-accessible processing for bounded, user-selected genomic datasets."""
import gzip
import io
import re
import shutil
import tempfile
from pathlib import Path
import numpy as np
import pandas as pd
import streamlit as st
from scipy import sparse
from scipy.io import mmread
from methods import normalize_counts, contrast, embedding, hicexplorer_region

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


def interval(text):
    m = re.fullmatch(r"([^:\s]+):(\d+)-(\d+)", text.replace(",", ""))
    if not m or int(m[2]) >= int(m[3]):
        raise ValueError("Enter chromosome:start-end in zero-based half-open coordinates.")
    return m[1], int(m[2]), int(m[3])


try:
    if mode == "Signal tracks":
        import pyBigWig
        tracks = st.file_uploader("ATAC, ChIP or RNA bigWig tracks", type=["bw","bigwig"], accept_multiple_files=True)
        assembly = st.text_input("Shared assembly", "dm6")
        region = st.text_input("Region", "chr2L:0-500000")
        unit = st.text_input("Shared signal unit", "CPM")
        bins = st.number_input("Requested bins", 4, 1500, 100)
        statistic = st.selectbox("Per-bin signal", ["mean","max","min","coverage"])
        if st.button("Extract signals"):
            chrom, lo, hi = interval(region)
            if not tracks or not assembly.strip() or not unit.strip():
                raise ValueError("Select tracks and identify their assembly and signal units.")
            if len({t.name for t in tracks}) != len(tracks):
                raise ValueError("Track names must be distinct.")
            edges = np.linspace(lo,hi,min(bins,hi-lo)+1,dtype=int)
            records=[]
            with tempfile.TemporaryDirectory() as folder:
                for i,t in enumerate(tracks):
                    with pyBigWig.open(save(t,folder,str(i)+".bw")) as bw:
                        if chrom not in bw.chroms() or hi > bw.chroms(chrom):
                            raise ValueError(f"{t.name} lacks the requested contig or interval.")
                        for a,b in zip(edges,edges[1:]):
                            val=bw.stats(chrom,int(a),int(b),type=statistic,exact=True)[0]
                            records.append(((a+b)/2000,val,t.name,"covered fraction" if statistic=="coverage" else unit,assembly+"|"+chrom+"|midpoint_kb"))
            result(pd.DataFrame(records,columns=["midpoint_kb","signal","track","unit","coordinate_system"]),
                   f"Exact per-bin {statistic}; {assembly}, {region}; {len(edges)-1} bins. Missing coverage remains blank. Track units are user-declared.")
    elif mode == "Hi-C contacts":
        import cooler
        f=st.file_uploader("Contact matrix (.cool, .mcool or HiCExplorer .h5)",type=["cool","mcool","h5"])
        res=st.number_input("Resolution in bp for multiresolution files",100,5000000,10000)
        region=st.text_input("Region","chr2L:0-500000")
        native_h5=f is not None and f.name.lower().endswith(".h5")
        balanced=st.checkbox("Use stored Cooler balancing weights",value=not native_h5,disabled=native_h5)
        if st.button("Extract contacts"):
            chrom,a,b=interval(region)
            with tempfile.TemporaryDirectory() as folder:
                p=save(f,folder,"matrix")
                if native_h5:
                    labels,mat=hicexplorer_region(p,chrom,a,b)
                    units="stored HiCExplorer values, source normalization preserved"
                else:
                    c=cooler.Cooler(p+(f"::/resolutions/{res}" if f.name.lower().endswith(".mcool") else ""))
                    start,stop=c.extent((chrom,a,b))
                    if stop-start>500:
                        raise ValueError("Select a region with at most 500 bins.")
                    if balanced and "weight" not in c.bins().columns:
                        raise ValueError("This resolution has no stored weight column. Select raw counts.")
                    mat=c.matrix(balance=balanced).fetch((chrom,a,b))
                    bins=c.bins()[start:stop]
                    labels=((bins.start+bins.end)/2000).to_numpy()
                    units=f"bin size {c.binsize} bp, "+("stored weight balancing" if balanced else "raw binned counts")
                frame=pd.DataFrame({"bin_x_kb":np.tile(labels,len(labels)), "bin_y_kb":np.repeat(labels,len(labels)), "contact":mat.ravel()})
            result(frame,f"{f.name} · {region} · {units}")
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
