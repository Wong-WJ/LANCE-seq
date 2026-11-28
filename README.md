# LANCE-seq

Analysis code for **LANCE-seq (Live-tissue Analysis via Needle-encoded Capture Extraction sequencing)**, a spatial transcriptomic platform using spatially encoded microneedle arrays to profile living tissues.

## Repository structure

- `Figure 3/`: mouse brain cell2location analysis; see its own README for inputs and environment.
- `Figure 4/`: final Figure 4F–I, including pseudobulk PCA, five gene sets and gene-level expression comparisons.
- `Figure 5/`: final Figure 5B–I and supplementary Figures S5–S9, including longitudinal expression, enrichment, zonation and spatial-autocorrelation changes.
- `FASTQ_preprocessing/`: sequencing read preprocessing scripts.
- `data/`: analysis-ready datasets and dataset documentation.
- `run_figures.py`: run Figure 4 and/or Figure 5 from any working directory, with saved notebook outputs.
- `requirements-figures45.txt`: tested Python package versions for Figures 4 and 5.

## Run Figures 4 and 5

Use Python 3.10 and place `LANCE8.h5ad` in `data/`. All paths in these two notebooks are relative to their figure folders.

```bash
python -m pip install -r requirements-figures45.txt
python run_figures.py --figure 4
python run_figures.py --figure 5
```

Running `python run_figures.py` executes both notebooks. The runner saves execution results and preview images back into each notebook. Alternatively, open `LANCE-seq_Figure4.ipynb` or `LANCE-seq_Figure5.ipynb` in Jupyter with the corresponding figure folder as the working directory, then restart the kernel and run all cells.

Each figure folder contains `outputs/` with high-resolution PNGs, editable-text PDFs, and `outputs/tables/` with intermediate and plotted data. Rerunning replaces the named outputs and keeps unrelated files. GO/KEGG analysis uses the frozen annotation files in `Figure 5/data/` and runs offline. Figure 5G retains 300 resampling draws; allow time for this cell to finish.

The figure READMEs map every output to its final uppercase panel label. Each analysis cell includes a brief Chinese and English explanation.

## Data

The liver input contains eight samples: healthy MN1, MN5 and CON3; sham MN3 and CON1; and APAP 6 h MN2, MN4 and CON2. MN1/MN2 are longitudinal captures from the same mouse. MN5/MN4 are healthy/APAP endpoint captures from different mice; CON3/CON2 are corresponding section measurements.

Raw sequencing data are deposited in the Genome Sequence Archive (GSA), National Genomics Data Center; see the manuscript for accession information. The mouse brain single-nucleus reference for Figure 3 is ArrayExpress `E-MTAB-11115`. See `data/README.md` for processed datasets.

## 中文使用说明

图4和图5已按最终图片编号整合。将 `LANCE8.h5ad` 放在 `data/` 中后，运行上面的命令即可，无需修改绝对路径。也可从对应图目录打开notebook，从上到下运行全部cell。结果包含PNG、可编辑文字PDF、notebook内预览及CSV中间表；GO/KEGG注释已随代码冻结，运行时无需联网。各cell附有简要中英文说明。
