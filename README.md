# Protein–Ligand Contact Explorer

[Open the live application](https://protein-ligand-contact-explorer.onrender.com/)

A Streamlit app for browsing geometric contacts between a ligand and amino-acid residues in a PDB structure.

In short: pick a protein chain, a ligand, and a distance cutoff, and it will output, for each residue near the ligand, the shortest distance between any of its heavy atoms and any heavy atom of the ligand, plus the count of heavy atom pairs within the distance cutoff, in an interactive table and 3D display. The table may be sorted, and downloaded as CSV.

## On Windows run

```powershell
py -3.13 -m venv .venv
.\.venv\Scripts\python.exe -m pip install -r requirements.txt
.\.venv\Scripts\python.exe -m streamlit run app.py
```

## Example structure

included example is from [RCSB PDB 1IEP](https://www.rcsb.org/structure/1IEP), mouse c-Abl kinase in complex with imatinib (STI-571), Nagar et al. (2002).

![Contact results](contacts.png)

![3D molecular visualization](structure.png)

## Scientific caveats

Distances and contact counts refer to coordinates in a PDB structure, not to binding free energies or to binding affinity in an experiment, and only to the first model of a PDB file.
