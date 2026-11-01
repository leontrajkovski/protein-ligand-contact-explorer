Protein–Ligand Contact Explorer

Small Streamlit app for exploring geometric contacts between a ligand and amino-acid residues in a PDB structure.

What it does:
Choose a protein chain, ligand, and distance cutoff. The app reports each nearby residue’s minimum heavy-atom distance and the number of atom pairs within the cutoff. Results appear in a sortable table, can be downloaded as CSV, and are shown in an interactive 3D view.

Run on Windows:
py -3.13 -m venv .venv
.\.venv\Scripts\python.exe -m pip install -r requirements.txt
.\.venv\Scripts\python.exe -m streamlit run app.py

Example structure:
The bundled example is RCSB PDB 1IEP: mouse c-Abl kinase bound to imatinib (STI-571), described by Nagar et al. (2002).

Scientific limits:
Distances and contact counts describe the coordinates in the structure file. They do not predict binding affinity or biological effectiveness. The app analyzes the first model in a PDB file.