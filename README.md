# Spatial transcriptomics of matched primary and recurrent glioblastoma from Indian patients reveals myeloid-inflammatory remodeling and a hypoxic lipid-associated macrophage niche

[![R](https://img.shields.io/badge/R-4.3.3-276DC3?logo=r&logoColor=white)](https://www.r-project.org/)
[![BulkSignalR](https://img.shields.io/badge/BulkSignalR-R%204.6.1-276DC3?logo=r&logoColor=white)](https://bioconductor.org/packages/BulkSignalR/)
[![Platform](https://img.shields.io/badge/platform-GeoMx%20DSP%20WTA-0A7E8C)](https://nanostring.com/products/geomx-digital-spatial-profiler/)
[![License: MIT](https://img.shields.io/badge/license-MIT-green.svg)](LICENSE)
[![Data: on request](https://img.shields.io/badge/data-locked%20%C2%B7%20on%20request-lightgrey)](#data-access)

**Authors:** Samiksha Kukal<sup>1</sup>, Bhanu Teja Korra<sup>2</sup>, Upasana Ray<sup>1</sup>, Himanshu Shekhar<sup>1</sup>, Tarushi Goyal<sup>1</sup>, Masood Nadeem<sup>1</sup>, Anjali Bhat<sup>1</sup>, Manju Moorthy<sup>3</sup>, Gopalakrishna Ramaswamy<sup>3</sup>, Subashani Singh<sup>2</sup>, Kshitij Agarwal<sup>4</sup>, Rahul Kumar<sup>2</sup>, Manoj Phalak<sup>4</sup>, Saran Kumar<sup>1,5,\*</sup>

<sup>1</sup> Vascular Biology and Cancer Laboratory, Kusuma School of Biological Sciences, Indian Institute of Technology Delhi, Hauz Khas, New Delhi 110016, India<br>
<sup>2</sup> Department of Biotechnology, Indian Institute of Technology Hyderabad, Kandi, Sangareddy, Telangana 502284, India<br>
<sup>3</sup> Theracues Innovations Pvt Ltd, B Block, No. 1436, 2nd Floor, Sahakar Nagar, Bengaluru, Karnataka 560092, India<br>
<sup>4</sup> Department of Neurosurgery, All India Institute of Medical Sciences, Ansari Nagar, New Delhi 110029, India<br>
<sup>5</sup> Lead contact<br>
<sup>\*</sup> Correspondence: ksaran@iitd.ac.in

We profiled patient-matched primary and recurrent glioblastoma (GBM) from Indian patients with GeoMx whole-transcriptome digital spatial profiling, sampling tumour regions split by GLUT1 staining.
Primary tumours were dominated by neural progenitor-like, proliferative and oxidative programs with stronger cytotoxic lymphocyte signatures.
Recurrent tumours showed myeloid and stromal expansion with interferon, NF-κB and JAK-STAT activation, and S100A9-TLR4 among the inferred myeloid-tumour interactions.
In primary tumours, GLUT1-high hypoxic regions carried a lipid-associated macrophage-like program (APOC1, SPP1, TREM2, C1Q).

**Paper DOI:** the link will be given after publication · **Data:** 🔒 available on request (see [Data access](#data-access))

---

## Contents

- [Study design](#study-design)
- [Workflow](#workflow)
- [Repository layout](#repository-layout)
- [Analysis steps](#analysis-steps)
- [Comparisons](#comparisons)
- [Data access](#data-access)
- [Packages](#packages)
- [Labs](#labs)
- [Citation](#citation)

## Study design

| | |
|---|---|
| Patients | 3 (Pt1, Pt2, Pt3), each with a primary and a recurrent tumour; Pt3 excluded (failed pre-profiling QC) |
| Platform | NanoString GeoMx DSP, Human Whole Transcriptome Atlas |
| ROIs | 24 profiled, 23 passed QC (11 pGBM: 6 GLUT1+, 5 GLUT1−; 12 rGBM: 6 GLUT1+, 6 GLUT1−) |

## Workflow

```mermaid
flowchart LR
    A[DCC + PKC files<br/>ROI annotation] --> B[Step 1: QC and<br/>Q3 normalization]
    B --> C[Step 2: Differential expression<br/>limma-voom, GSEA]
    B --> D[Steps 3-5: Cell deconvolution<br/>SafeTME, single-cell, CIBERSORT]
    B --> E[Steps 6-7: ESTIMATE and<br/>PROGENy scores]
    B --> F[Step 8: Ligand-receptor<br/>BulkSignalR]
```

## Repository layout

```
├── R/                     shared functions (QC, differential expression, deconvolution, ligand-receptor)
├── analysis/              analysis steps 01-08, run in order
├── resources/             BulkSignalR reference files (used offline)
├── processed_data/        🔒 data available on request
├── environment/           package installation script and the versions we used
└── docs/data.md           input files and the tables each step writes
```

## Analysis steps

| Step | Script | Method |
|:---:|---|---|
| 1 | [`01_qc_normalization.R`](analysis/01_qc_normalization.R) | GeomxTools segment and probe QC, LOQ gene filter (4 × negative-probe geometric mean, detected in ≥ 10% of ROIs), Q3 normalization |
| 2 | [`02_differential_expression.R`](analysis/02_differential_expression.R) | limma-voom; pre-ranked GSEA (fgsea) on MSigDB gene sets |
| 3 | [`03_deconvolution_safetme.R`](analysis/03_deconvolution_safetme.R) | SpatialDecon with the SafeTME matrix |
| 4 | [`04_deconvolution_single_cell.R`](analysis/04_deconvolution_single_cell.R) | SpatialDecon with a GBM single-cell profile (GSE229779) |
| 5 | [`05_deconvolution_cibersort.R`](analysis/05_deconvolution_cibersort.R) | CIBERSORT with LM22 (IOBR) |
| 6 | [`06_estimate_scores.R`](analysis/06_estimate_scores.R) | ESTIMATE stromal, immune and purity scores (IOBR) |
| 7 | [`07_progeny.R`](analysis/07_progeny.R) | PROGENy pathway activity |
| 8 | [`08_ligand_receptor_bulksignalr.R`](analysis/08_ligand_receptor_bulksignalr.R) | BulkSignalR differential ligand-receptor inference |

Steps 3-7 compare every score between the two groups of each comparison with a two-sided Wilcoxon rank-sum test (BH correction within each method).

## Comparisons

| Question | ROIs used | Test (n) | Reference (n) |
|---|---|---|---|
| Recurrent vs primary | all 23 | rGBM (12) | pGBM (11) |
| GLUT1+ vs GLUT1− niche in primary tumours | 11 pGBM | GLUT1+ (6) | GLUT1− (5) |
| GLUT1+ vs GLUT1− niche in recurrent tumours | 12 rGBM | GLUT1+ (6) | GLUT1− (6) |

## Data access

**Paper:** Spatial transcriptomics of matched primary and recurrent glioblastoma from Indian patients reveals myeloid-inflammatory remodeling and a hypoxic lipid-associated macrophage niche

**Paper DOI:** the link will be given after publication.

🔒 **The data are available on request.** Because the data come from patient tissue, the processed gene expression data are shared by the data access contact.

**How to get access.** We are happy to share the data for academic research. Please email the data access contact, Subashani Singh (bt23resch11018@iith.ac.in), with your name, institution, and a short note on how you plan to use the data. Because the data come from patient tissue, access is given subject to institutional ethics approval and a data use agreement. Once the request is approved, the data access contact will send you the data. The steps are on the [data page](processed_data/README.md#how-to-request-access).

## Packages

Steps 1-7 use R 4.3.3. Step 8 uses R 4.6.1, because BulkSignalR 1.5.0 needs R ≥ 4.5. [`environment/install_packages.R`](environment/install_packages.R) installs everything.

| Used for | Package | Version |
|---|---|---|
| Reading GeoMx data, QC | GeomxTools | 3.6.2 |
| | NanoStringNCTools | 1.10.1 |
| Differential expression | limma | 3.58.1 |
| | edgeR | 4.0.16 |
| GSEA | fgsea | 1.37.4 |
| | msigdbr | 26.1.0 |
| Deconvolution (SafeTME, single-cell) | SpatialDecon | 1.12.3 |
| CIBERSORT, ESTIMATE | IOBR (GitHub) | 2.2.3 |
| Pathway activity | progeny | 1.24.0 |
| Ligand-receptor (R 4.6.1) | BulkSignalR | 1.5.0 |

## Labs

| Lab | Institute |
|---|---|
| [SK Lab (Saran Kumar Lab)](sklab.iitd.ac.in) | Kusuma School of Biological Sciences, IIT Delhi |
| [Computational Genomics & Transcriptomics (CG&T) Lab](https://people.iith.ac.in/rahulk/) | Department of Biotechnology, IIT Hyderabad |

## Citation

If you use this code or the data, please cite the paper:

> Spatial transcriptomics of matched primary and recurrent glioblastoma from Indian patients reveals myeloid-inflammatory remodeling and a hypoxic lipid-associated macrophage niche.
> DOI: the link will be given after publication.

## License

[MIT](LICENSE)
