CellPPD-MOD 2

Prediction and design of chemically modified cell-penetrating peptides (CPPs)

CellPPD-MOD 2 is a standalone command-line tool that predicts whether a peptide containing natural and/or chemically modified residues is cell-penetrating. It can work from three kinds of input:

Module	Input	Features	Model
Sequence-based	Peptide sequences (FASTA)	Dipeptide composition (DPC)	XGBoost
Chemical structure	SMILES strings	PaDEL fingerprints	XGBoost
Tertiary structure	PDB files (converted to SDF with Open Babel)	PaDEL fingerprints	XGBoost
Design	A single peptide sequence	—	Uses the models above

The same methods are available as a web server: https://webs.iiitd.edu.in/raghava/cellppdmod2/

Developed by Raghava's Group, Department of Computational Biology, IIIT-Delhi.

Requirements
Python 3.8 or later
Python packages listed in requirements.txt (scikit-learn, XGBoost, joblib, pandas, numpy)
Java Runtime Environment (Java 6 or later): needed by PaDEL-Descriptor for the chemical and structure modules
Open Babel: needed by the structure module to convert PDB files to SDF

The sequence-based module needs only Python and the packages in requirements.txt.

Installation
1. Clone the repository
bash
git clone https://github.com/raghavalab/cellppdmod2.git
cd cellppdmod2
2. Install the Python packages
bash
pip install -r requirements.txt
3. Install Java and Open Babel (for the chemical and structure modules)

Using conda (any operating system):

bash
conda install -c conda-forge openjdk openbabel

Ubuntu / Debian:

bash
sudo apt install default-jre openbabel

macOS (Homebrew):

bash
brew install openjdk open-babel

Check that both are installed:

bash
java -version
obabel -V
Usage

Run any script with -h to see all of its options.

Sequence-based prediction
bash
python cellppdmod2_sequence_1.py -i input.fasta -o results.csv --format FASTA
Chemical structure (SMILES) prediction
bash
python cellppdmod2_chemical.py -i input.smi -o results.csv
Tertiary structure (PDB) prediction
bash
python cellppdmod2_structure.py -i input.pdb -o results.csv
Design
bash
python cellppdmod2_design.py --sequence GRKKRRQRRR --mode seq --output results.csv
Input formats
Module	Format
Sequence-based	FASTA file, one or more peptides
Chemical structure	Plain-text .smi file, one SMILES string per line
Tertiary structure	PDB file
Design	Peptide sequence given directly on the command line
Output

Each module writes its predictions to the CSV file given with -o / --output.

Repository structure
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
Datasets

The training and validation datasets will be available from the web server's download page after the paper is published.
