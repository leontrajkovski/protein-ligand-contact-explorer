import streamlit as st
import numpy as np
import pandas as pd
import py3Dmol
from pathlib import Path
from io import StringIO
from Bio.PDB import PDBParser
from Bio.PDB.Polypeptide import is_aa


st.set_page_config(page_title="Protein–Ligand Contact Explorer")


def heavy_atom_coordinates(residue):
    atoms = [
        atom for atom in residue
        if atom.element.strip().upper() not in {"H", "D"}
    ]
    return np.array([atom.coord for atom in atoms], dtype=float)


def find_contacts(chain, ligand_residue, cutoff):
    ligand_coords = heavy_atom_coordinates(ligand_residue)
    results = []

    for residue in chain:
        if residue is ligand_residue or not is_aa(residue, standard=False):
            continue

        protein_coords = heavy_atom_coordinates(residue)
        if len(protein_coords) == 0 or len(ligand_coords) == 0:
            continue

        differences = protein_coords[:, None, :] - ligand_coords[None, :, :]
        distances = np.linalg.norm(differences, axis=2)
        minimum_distance = float(distances.min())
        pair_count = int(np.count_nonzero(distances <= cutoff))

        if minimum_distance <= cutoff:
            results.append({
                "Residue": f"{residue.get_resname()} {residue.id[1]}",
                "Residue number": residue.id[1],
                "Minimum Distance (Å)": round(minimum_distance, 3),
                "Atom-Pair Count": pair_count,
            })

    return results


st.title("Protein–Ligand Contact Explorer")
st.write("Explore protein–ligand contacts in a local PDB structure.")
st.caption("Geometric contacts describe proximity; they do not predict binding affinity or biological effectiveness.")
st.caption("The app uses the first model in a PDB file.")
st.caption("Example: mouse c-Abl kinase with imatinib (STI-571), Nagar et al. (2002), [RCSB PDB 1IEP](https://www.rcsb.org/structure/1IEP).")

use_example = st.checkbox("Use bundled example: PDB 1IEP")
pdb_file = st.file_uploader("Upload a PDB file", type=["pdb"])

if pdb_file is not None or use_example:
    try:
        if use_example:
            example_path = Path(__file__).parent / "data" / "1IEP.pdb"
            pdb_text = example_path.read_text(encoding="utf-8")
        else:
            pdb_text = pdb_file.getvalue().decode("utf-8")

        structure = PDBParser(QUIET=True).get_structure(
            "uploaded_structure",
            StringIO(pdb_text),
        )
        model = structure[0]
    except Exception as error:
        st.error(f"Could not read this PDB file: {error}")
        st.stop()

    chain_ids = [
        chain.id
        for chain in model
        if any(is_aa(residue, standard=False) for residue in chain)
    ]

    if not chain_ids:
        st.warning("No protein chains found in this structure.")
        st.stop()

    selected_chain_id = st.selectbox("Protein chain", chain_ids)
    selected_chain = model[selected_chain_id]

    ligand_options = []
    for residue in selected_chain:
        is_hetero = residue.id[0] != " "
        is_water = residue.get_resname() in {"HOH", "WAT"}

        if is_hetero and not is_water and len(residue) > 1:
            label = f"{residue.get_resname()} — residue {residue.id[1]}"
            ligand_options.append((label, residue))

    if not ligand_options:
        st.warning("No multi-atom ligand candidates found in this chain.")
        st.stop()

    ligand_labels = [label for label, residue in ligand_options]
    selected_label = st.selectbox("Ligand", ligand_labels)
    selected_ligand = next(
        residue for label, residue in ligand_options
        if label == selected_label
    )

    st.write(f"Selected chain: {selected_chain_id}")
    st.write(f"Selected ligand: {selected_label}")
    cutoff = st.slider("Contact cutoff (Å)", 2.0, 6.0, 4.0, 0.1)
    results = find_contacts(selected_chain, selected_ligand, cutoff)

    if results:
        results_df = pd.DataFrame(results).sort_values("Minimum Distance (Å)")
        st.dataframe(results_df, hide_index=True)
        st.download_button(
            "Download results as CSV",
            results_df.to_csv(index=False),
            file_name="protein_ligand_contacts.csv",
            mime="text/csv",
        )

        st.subheader("3D View")
        view = py3Dmol.view(width=700, height=500)
        view.addModel(pdb_text, "pdb")
        view.setStyle({"cartoon": {"color": "spectrum"}})
        view.setStyle(
            {
                "chain": selected_chain_id,
                "resn": selected_ligand.get_resname(),
                "resi": selected_ligand.id[1],
            },
            {"stick": {"colorscheme": "Jmol"}},
        )

        for residue_number in results_df["Residue number"]:
            view.setStyle(
                {"chain": selected_chain_id, "resi": int(residue_number)},
                {"stick": {"colorscheme": "Jmol"}},
            )

        view.zoomTo()
        view.rotate(90, "vz")
        st.iframe(view.write_html(), height=520)
    else:
        st.info("No amino-acid residues are within this cutoff.")