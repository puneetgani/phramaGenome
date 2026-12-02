# phramaGenome

[![Python](https://img.shields.io/badge/python-3.x-3776AB?logo=python&logoColor=white)](https://www.python.org/)
[![Docker](https://img.shields.io/badge/PharmCAT-3.4.0-2496ED?logo=docker&logoColor=white)](https://hub.docker.com/r/pgkb/pharmcat)

A pharmacogenomics pipeline that runs PharmCAT in Docker and optionally queries AlphaGenome on a VCF.

## Overview

`run_pipeline.py` takes a bgzipped, tabix-indexed GRCh38 VCF, runs [PharmCAT](https://pharmcat.org/) via the `pgkb/pharmcat:3.4.0` Docker image, and can call AlphaGenome when `ALPHAGENOME_API_KEY` is set. Helper scripts under `scripts/` fetch 1000 Genomes samples and run the pipeline over a cohort. Pipeline logic lives in the `pgx/` package. Input VCFs and result directories are not committed.

## Features

- `python run_pipeline.py <vcf.gz>` with flags for sample name, output directory, outside calls, and related options
- Dockerized PharmCAT 3.4.0 (`pgkb/pharmcat:3.4.0`)
- Optional AlphaGenome API integration
- `scripts/fetch_1kg.py` to obtain 1000 Genomes / NYGC VCFs
- `scripts/run_cohort.py` to process a cohort

## Tech stack

Python, Docker (PharmCAT 3.4.0), `alphagenome`, pandas, pyarrow, pysam, requests, `python-dotenv`. See `requirements.txt`.

## Project structure

```
.
├── run_pipeline.py
├── requirements.txt
├── .env.example
├── pgx/                     # PharmCAT, scoring, reporting helpers
└── scripts/
    ├── fetch_1kg.py
    └── run_cohort.py
```

VCF inputs and results are not committed.

## Setup

**Prerequisites:** Python 3, Docker, and (optionally) an AlphaGenome API key. The VCF must be bgzipped and tabix-indexed.

```bash
git clone https://github.com/puneetgani/phramaGenome.git
cd phramaGenome
python -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
cp .env.example .env
```

`.env.example` contains:

```bash
ALPHAGENOME_API_KEY=
```

Leave the key empty to skip AlphaGenome, or paste your key locally. Do not commit `.env`.

Pull the PharmCAT image:

```bash
docker pull pgkb/pharmcat:3.4.0
```

## Usage

```bash
python run_pipeline.py path/to/sample.vcf.gz
python run_pipeline.py path/to/sample.vcf.gz --sample SAMPLE_ID --out results/

# Optional helpers
python scripts/fetch_1kg.py
python scripts/run_cohort.py
```

Other flags include `--outside-calls`, `--absent-to-ref`, `--cyp2d6-research`, `--skip-pharmcat`, `--calibration`, and `--max-variants`. See `python run_pipeline.py --help`.

## Data & models

VCF inputs and pipeline outputs are **not** included. Typical public sources include the [1000 Genomes Project](https://www.internationalgenome.org/) / NYGC releases. PharmCAT itself is pulled as a Docker image; no local model weights are shipped in this repo.

## Disclaimer

This project is for research and education only. It is **not** a medical device and is **not for clinical use**. Pharmacogenomic reports from this pipeline must not be used to make treatment decisions without a qualified clinician and a validated laboratory workflow.


Created by [Puneet Gani](https://github.com/puneetgani).
