# Helicase-assisted CRISPR editing of a giant dinoflagellate genome

Python code for the figure panels and statistical analyses in [Chen et al. (2026), *bioRxiv*](https://doi.org/10.64898/2026.12.13.773625).

## Quick start

Download Datasets S1–S6 from the [preprint’s supplementary files](https://www.biorxiv.org/content/10.64898/2026.12.13.773625v1) and place the original Excel workbooks in `data/` at the repository root.

To include Figure S6A statistics, add Dataset S7 without resaving it. Both versions support the four-lineage analysis. Only the six-lineage version also generates Figure S6.

Run these commands from the repository root with Python 3.10 or later.

```bash
python -m pip install -r requirements.txt
python run_all.py --source data
```

Each run replaces the generated files in `figures/` and `results/`.

## Citation

Chen Z, Lin Z, Wang J, Guo C, Xu C, Tang W, Francoeur A, Zhao Q, Zhao B, Li Q, Huang Y, Kong F, Zhang Q, Yan T, Lin S, Yu R. Helicase-assisted CRISPR editing of a giant dinoflagellate genome establishes *sxtA4* as required for saxitoxin synthesis. *bioRxiv* [Preprint]. Version 1, posted 18 December 2026. [https://doi.org/10.64898/2026.12.13.773625](https://doi.org/10.64898/2026.12.13.773625)

[BibTeX](CITATION.bib) · [Citation metadata](CITATION.cff) · [MIT License](LICENSE)
