# Atlas processing and figure methods

The [public studio](https://lubna-younas.github.io/Drosophila-TE-landscape/) opens without an account. It includes a study catalogue, archive sample and run search, six assay views, chromosome-level TE reference annotations, and downloadable source tables. Date and coverage appear under **Data catalogue → VSC5 inventory snapshot**. File counts include historical attempts. Archive accessions, study memberships, distinct biological samples and successful analyses are different quantities.

## Prepare a table from a native file

Open a [GitHub Codespace on the atlas branch](https://codespaces.new/Lubna-Younas/Drosophila-TE-landscape?ref=Dosage-Compensation). The dev container installs the Python environment. Run the following in the Codespace terminal and open forwarded port 8501. Keep the port private for unpublished files. Codespaces uses the account's compute and storage allowance.

```bash
streamlit run atlas_compute/app.py --server.address 0.0.0.0
```

The same server runs on any machine with Python 3.11 and the dependencies in [requirements.txt](requirements.txt). Uploaded files go to the selected server. Files imported directly into the public figure studio are parsed in the browser.

| Inputs | Calculation | Output |
|---|---|---|
| One or more bigWigs, shared assembly | Exact mean, maximum, minimum or covered fraction in aligned intervals. Enter the source units. Region uses zero-based, half-open coordinates. | Interval midpoints, track, signal, unit and coordinate system |
| Cooler or multiresolution Cooler | Choose the chromosome and interval on each axis, the stored resolution, and raw counts or balancing weights. | Long-form contact matrix with coordinates in kb |
| HiCExplorer HDF5 | Read the CSR matrix and stored bin intervals, mirror triangular storage, apply stored masked bins. The source file determines normalization. | Contact table with independent chromosome axes and specimen labels |
| RNA AnnData or feature-by-cell sparse Matrix Market | Inspect stored UMAP, or normalize to 10,000 counts per cell, log-transform, select up to 2,000 variable features, apply centred PCA and seeded UMAP. | One row per selected cell with coordinates and an optional existing observation label |
| ATAC AnnData or sparse Matrix Market | Inspect stored UMAP, or apply per-cell term frequency, inverse document frequency, truncated SVD and UMAP. Drop the first LSI component. | Coordinates and supplied observation labels |
| Bulk feature-by-library count TSV | Original counts, CPM or median-of-ratios size factors | Feature, library and normalized measurement |
| Two groups of bulk libraries | Select at least three independent biological replicates per group. Welch on log2(normalized + 1) or two-sided asymptotic Mann–Whitney. Adjust across finite feature tests using BH, BY, Holm or Bonferroni. Fold change uses a pseudocount of one. | Group means, log2 fold change, P and adjusted P |

For raw count normalization include every feature that contributes to the library size. Independent groups assume separate biological specimens. Paired, blocked and multi-factor experiments require an appropriate external design model. A cell or technical run does not provide biological replication. Imported differential-expression tables can also supply model-based raw P values.

The processing interface accepts Streamlit's default upload size of 200 MB per file. New embeddings sample up to 12,000 cells with a recorded seed; contact extraction supports up to 500 × 500 bins. These are interactive regional and matrix analyses. Normalization of raw sequencing reads, peak calling and whole-genome contact-map construction require upstream pipelines.

## Style and export

Load a built-in example or import a UTF-8 TSV or CSV with unique headers. Heatmaps require one value per X–Y pair. Dot area can encode annotated genomic copy count when the input includes that measurement. Scatter and line plots can use a separate group or cluster column. Unmeasured entries should be blank. A numeric zero denotes a measured zero.

Select **Sample type / tissue** and **Developmental stage** above the plot to see the available experiments. Choose a library when the experiment contains several. Each assay lists its plot-ready samples. The catalogue also includes studies whose files still need processing.

Hi-C uses genomic coordinates on both axes. Choose the same chromosome for a cis contact map or different chromosomes for a trans map. For locus-resolved bulk RNA, TE annotations and ATAC peak counts, **Compare on X and Y axes** matches observations by TE family, TE class or nuclear cycle, respectively. A point gives that feature’s measurement on each selected chromosome. A family needs a measured entry on both chromosomes to enter the plot. UMAP coordinates describe cells, and genome-wide expression summaries have no chromosome assignments.

Use **Filter observations** to retain one stage, tissue, class or other column value. Corrections and transformations retain the original table as their reference. Use **Encoding & statistics** for log transforms, a within-table Z-score, or CPM with a full-library denominator. If a column supplies raw P values, the studio adjusts all finite tests in the loaded table before drawing stars at 0.05, 0.01 and 0.001. Import the original hypothesis family before applying a correction. Choose **Plotted values** to download transformed measurements, adjusted P values and stars.

To overlay regional signals, choose a line plot in original units and add up to three sorted tables. Each overlay includes the selected X column, `signal`, `unit` and `coordinate_system`. For the H3K27me3 example the identifier is `dm6|chr2L|midpoint_kb`. An imported base track uses the same identifier on every row. Each track keeps its own scale. Independent cell embeddings need a validated integration before sharing an axis.

Export the figure as SVG, PDF or PNG at the selected dimensions. Keep the source table, plotted values and settings JSON alongside the figure. The SVG and PDF preserve vector marks and text where the renderer supports them. Matrix pixels may be embedded as a raster.

## Example provenance

- The chromosome-resolved *D. melanogaster* RNA view sums Telescope fragment estimates by FlyBase repeat family and chromosome. The library selector gives the archive run, tissue, stage and available sex or condition. CPM uses all input fragments for that run. Copy number, mappability, and coverage affect chromosome comparisons.
- Other bulk RNA examples use the exploratory multimapping-aware TE subclass estimates for archived libraries. The table identifies each BioProject and library. These values measure TE-associated RNA in CPM.
- The [GSE83851](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE83851) view counts WT peak intervals flagged open at each sampled nuclear cycle in the deposited annotated peak table.
- The [(GSE140540) WT embryo matrix](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE140540) provides a 1 Mb overview of the major dm6 chromosome arms. Each pixel sums finite 10 kb ICE values from the deposited upper triangle once. A 480 kb region on 2L is also available at 10 kb.
- The [GSE214704](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE214704) neural maps use deposited 512 kb counts across the same seven chromosomes. Select embryonic glia, neurons or neuroblasts, or larval and adult CNS. Read the genotype in the selected dataset. These counts and the embryo ICE values have different units.
- The eight ChIP tracks show raw 10 kb alignment midpoint counts. Whole embryos, whole larvae, adult heads, adult head neurons and testes have distinct sample labels. Histone mark, genotype or treatment where reported, and MAPQ filtering accompany the plot. For example, choose larval H3K27me3 on the [mutant male](https://www.ebi.ac.uk/ena/browser/view/SRR26965490) or [wild-type female](https://www.ebi.ac.uk/ena/browser/view/SRR26965487) library.
- RNA examples display deterministic previews of seven separately computed embeddings. Leiden cluster numbers are local to each embedding. The example caption records the full QC-passing cell count and the displayed subset.
- The [GSE190130](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE190130) single-cell accessibility views summarize up to 120 peak rows per major chromosome across the first 64 barcode columns of each named matrix. This preview supports inspection of the file; lineage or stage inference needs QC, replication and the full relevant data.
