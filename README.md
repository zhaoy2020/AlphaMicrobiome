[![PyPI version](https://img.shields.io/pypi/v/AlphaMicrobiome.svg?style=flat-square&logo=pypi)](https://pypi.org/project/AlphaMicrobiome/)
[![Python versions](https://img.shields.io/pypi/pyversions/AlphaMicrobiome.svg?style=flat-square&logo=python)](https://pypi.org/project/AlphaMicrobiome/)
[![License](https://img.shields.io/github/license/zhaoy2020/AlphaMicrobiome.svg?style=flat-square)](LICENSE)
[![GitHub stars](https://img.shields.io/github/stars/zhaoy2020/AlphaMicrobiome.svg?style=flat-square&logo=github)](https://github.com/zhaoy2020/AlphaMicrobiome/stargazers)
[![GitHub Actions Workflow Status](https://github.com/zhaoy2020/AlphaMicrobiome/actions/workflows/main.yml/badge.svg)](https://github.com/zhaoy2020/AlphaMicrobiome/actions)

# AlphaMicrobiome

AlphaMicrobiome is an integrated Python and R toolkit for microbiome data analysis, designed to provide efficient and reproducible analytical solutions. It supports workflows from microbiome data preprocessing and diversity analysis to statistical testing, ecological analysis, machine learning, and visualization.

---

# Features

- **End‑to‑end workflows** – Support for raw sequencing data (FASTQ, FASTA), OTU/ASV tables, and metadata integration.
- **Alpha diversity estimation** – Shannon, Simpson, Chao1, ACE, Faith’s PD, and more.
- **Beta diversity analysis** – UniFrac (weighted/unweighted), Bray‑Curtis, Jaccard.
- **Taxonomic composition** – Phylum‑to‑genus level summarization with interactive bar plots.
- **Statistical comparisons** – PERMANOVA, ANOSIM, DESeq2‑like differential abundance, LEfSe wrapper.
- **Visualization** – PCA, PCoA, NMDS, heatmaps, rarefaction curves.
- **ython and R integration** – Combined use of Python and R for microbiome and ecological analyses.

---

# Study-specific code

The repository includes the Python and R scripts used for the analyses and figure generation in our potato soil microbiome study. These scripts cover major analyses including diversity, community composition, environmental associations, community assembly, microbial networks, functional prediction, and figure generation.

---

# Installation

Download and install from GitHub:

```bash
git clone https://github.com/zhaoy2020/AlphaMicrobiome.git
cd AlphaMicrobiome
pip install -e .
```

Install directly from PyPi:

```bash
pip install AlphaMicrobiome
```

# Tutorial

Detailed tutorials and examples can be found in the notebooks and analysis scripts.

# Contributing

We welcome contributions! Please follow these steps:

1. Fork the repository and clone it locally.
2. Create a new branch: git checkout -b feature/your-feature-name.
3. Install development dependencies: pip install -e .[dev].
4. Write tests under tests/ and ensure all tests pass: pytest tests/.
5. Update documentation and examples as needed.
6. Push to your fork and open a Pull Request.

# Citation
1. [Zhao, Y., Chen, W., Shen, H., Xu, Y., Wang, Z., Wang, Q., 2026. Amplicon sequencing dataset of rhizosphere microbiomes associated with potato cultivation in Southwest China. Scientific Data. https://doi.org/10.1038/s41597-026-08622-0.](https://doi.org/10.1038/s41597-026-08622-0)
2. [Zhao, Y., Huang, J., Liu, Z., Martin, F.M., Li, Y., Zeng, Q., Wang, Q., Wang, Z., 2026. Rhizosphere association consistently structures soil microbial communities in potato agroecosystems across nationwide environmental and management gradients. Microbiol. Res. 317, 128900. https://doi.org/10.1016/j.micres.2026.128900.](https://doi.org/10.1016/j.micres.2026.128900)