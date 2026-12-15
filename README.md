<h1 align="center">CellPPD-MOD 2</h1>

<p align="center">
  <b>Prediction and design of chemically modified cell-penetrating peptides (CPPs)</b>
</p>

<p align="center">
  <img src="https://img.shields.io/badge/python-3.8%2B-blue" alt="Python 3.8+">
  <img src="https://img.shields.io/badge/model-XGBoost-orange" alt="XGBoost">
  <img src="https://img.shields.io/badge/platform-Linux%20%7C%20macOS%20%7C%20Windows-lightgrey" alt="Platform">
  <a href="https://webs.iiitd.edu.in/raghava/cellppdmod2/"><img src="https://img.shields.io/badge/web%20server-visit-brightgreen" alt="Web server"></a>
</p>

<p align="center">
  <a href="https://webs.iiitd.edu.in/raghava/cellppdmod2/">Web server</a> •
  <a href="#installation">Installation</a> •
  <a href="#usage">Usage</a> •
  <a href="#citation">Citation</a>
</p>

---

## 📖 Overview

**CellPPD-MOD 2** is a standalone command-line tool that predicts whether a peptide containing natural and/or chemically modified residues is cell-penetrating. It works from three kinds of input and also includes a design module.

| Module | Input | Features | Model |
|:--|:--|:--|:--|
| 🧬 Sequence-based | Peptide sequences (FASTA) | Dipeptide composition (DPC) | XGBoost |
| ⚗️ Chemical structure | SMILES strings | PaDEL fingerprints | XGBoost |
| 🧊 Tertiary structure | PDB files (converted to SDF with Open Babel) | PaDEL fingerprints | XGBoost |
| ✏️ Design | A single peptide sequence | — | Uses the models above |

> [!TIP]
> Don't want to install anything? The same methods are available online at the **[CellPPD-MOD 2 web server](https://webs.iiitd.edu.in/raghava/cellppdmod2/)**.

Developed by **Raghava's Group, Department of Computational Biology, IIIT-Delhi**.

---

## 📑 Contents

- [Requirements](#requirements)
- [Installation](#installation)
- [Usage](#usage)
- [Repository structure](#repository-structure)
- [Datasets](#datasets)
- [Citation](#citation)
- [License](#license)

---

<a id="requirements"></a>
## ⚙️ Requirements

- **Python 3.8 or later**
- Python packages listed in [`requirements.txt`](requirements.txt): scikit-learn, XGBoost, joblib, pandas, numpy
- **Java Runtime Environment (Java 6 or later)**: needed by PaDEL-Descriptor
- **Open Babel**: needed to convert PDB files to SDF

> [!NOTE]
> The **sequence-based** module needs only Python and the packages in `requirements.txt`.
> Java is needed for the **chemical** and **structure** modules, and Open Babel for the **structure** module.

---

<a id="installation"></a>
## 🚀 Installation

**1. Clone the repository**

```bash
git clone https://github.com/raghavalab/cellppdmod2.git
cd cellppdmod2
```

**2. Install the Python packages**

```bash
pip install -r requirements.txt
```

**3. Install Java and Open Babel** (for the chemical and structure modules)

<details>
<summary><b>Using conda (any operating system)</b></summary>

```bash
conda install -c conda-forge openjdk openbabel
```
</details>

<details>
<summary><b>Ubuntu / Debian</b></summary>

```bash
sudo apt install default-jre openbabel
```
</details>

<details>
<summary><b>macOS (Homebrew)</b></summary>

```bash
brew install openjdk open-babel
```
</details>

**4. Check the installation**

```bash
java -version
obabel -V
```

---

<a id="usage"></a>
## 💻 Usage

> [!TIP]
> Run any script with `-h` to see all of its options, e.g. `python cellppdmod2_chemical.py -h`

### 🧬 Sequence-based prediction

```bash
python cellppdmod2_sequence_1.py -i input.fasta -o results.csv --format FASTA
```

### ⚗️ Chemical structure (SMILES) prediction

```bash
python cellppdmod2_chemical.py -i input.smi -o results.csv
```

### 🧊 Tertiary structure (PDB) prediction

```bash
python cellppdmod2_structure.py -i input.pdb -o results.csv
```

### ✏️ Design

```bash
python cellppdmod2_design.py --sequence GRKKRRQRRR --mode seq --output results.csv
```

### Input formats

| Module | Format |
|:--|:--|
| Sequence-based | FASTA file, one or more peptides |
| Chemical structure | Plain-text `.smi` file, one SMILES string per line |
| Tertiary structure | PDB file |
| Design | Peptide sequence given directly on the command line |

### Output

Each module writes its predictions to the CSV file given with `-o` / `--output`.

---

<a id="repository-structure"></a>
## 📂 Repository structure

```
cellppdmod2/
├── README.md
├── LICENSE
├── requirements.txt
├── cellppdmod2_sequence_1.py               # sequence-based prediction
├── cellppdmod2_chemical.py                 # SMILES-based prediction
├── cellppdmod2_structure.py                # PDB-based prediction
├── cellppdmod2_design.py                   # design module
├── sequence_model.joblib                   # XGBoost model, DPC features
├── chemical_model.joblib                   # XGBoost model, PaDEL fingerprints from SMILES
├── str_based_fp_result_best_model.joblib   # XGBoost model, PaDEL fingerprints from PDB-derived SDF
├── PaDEL-Descriptor/                       # PaDEL-Descriptor (Java) used for fingerprints
└── example/                                # example input files
```

---

<a id="datasets"></a>
## 📊 Datasets

> [!NOTE]
> The training and validation datasets will be available from the [web server's download page](https://webs.iiitd.edu.in/raghava/cellppdmod2/download.html) after the paper is published.

---

<a id="citation"></a>
## 📝 Citation

If you use CellPPD-MOD 2, please cite:

> [!IMPORTANT]
> *Citation will be added after publication.*

The first version of this method:

```
Kumar V, Agrawal P, Kumar R, Bhalla S, Usmani SS, Varshney GC, Raghava GPS (2018).
Prediction of cell-penetrating potential of modified peptides containing natural and
chemically modified residues. Frontiers in Microbiology 9:725.
https://doi.org/10.3389/fmicb.2018.00725
```

---

<a id="license"></a>
## 📄 License

See the [LICENSE](LICENSE) file.

---

<p align="center">
  Raghava's Group • Department of Computational Biology • IIIT-Delhi
</p>
