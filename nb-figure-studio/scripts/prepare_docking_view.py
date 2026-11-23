#!/usr/bin/env python3
"""Prepare a CB-Dock2-style receptor-ligand complex for a web figure.

The script only standardizes PDB records and computes descriptive distances.
It does not dock, rescore, or infer interaction chemistry.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import shutil
from dataclasses import dataclass
from pathlib import Path


WATER_RESNAMES = {"HOH", "WAT", "DOD"}


@dataclass(frozen=True)
class Atom:
    serial: int
    record: str
    atom_name: str
    residue_name: str
    chain: str
    residue_number: str
    insertion_code: str
    element: str
    xyz: tuple[float, float, float]
    line: str


def parse_float_field(line: str, start: int, end: int, field: str) -> float:
    try:
        return float(line[start:end].strip())
    except ValueError as exc:
        raise ValueError(f"Invalid PDB {field}: {line.rstrip()}") from exc


def parse_atom(line: str) -> Atom:
    record = line[0:6].strip()
    atom_name = line[12:16].strip()
    residue_name = line[17:20].strip()
    chain = line[21].strip()
    residue_number = line[22:26].strip()
    insertion_code = line[26].strip()
    element = line[76:78].strip().upper()
    if not element:
        element = next((char for char in atom_name if char.isalpha()), "").upper()
    return Atom(
        serial=int(line[6:11].strip() or 0),
        record=record,
        atom_name=atom_name,
        residue_name=residue_name,
        chain=chain,
        residue_number=residue_number,
        insertion_code=insertion_code,
        element=element,
        xyz=(
            parse_float_field(line, 30, 38, "x coordinate"),
            parse_float_field(line, 38, 46, "y coordinate"),
            parse_float_field(line, 46, 54, "z coordinate"),
        ),
        line=line.rstrip("\n"),
    )


def distance(a: tuple[float, float, float], b: tuple[float, float, float]) -> float:
    return math.sqrt(sum((x - y) ** 2 for x, y in zip(a, b)))


def residue_label(atom: Atom) -> str:
    insertion = atom.insertion_code
    return f"{atom.residue_name.title()}{atom.residue_number}{insertion}"


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("pdb", type=Path, help="CB-Dock2 protein-ligand complex PDB")
    parser.add_argument(
        "--ligand-resname",
        default="UNL",
        help="Ligand residue name in the complex PDB (default: UNL)",
    )
    parser.add_argument(
        "--receptor-chain",
        default="",
        help="Optional receptor chain to retain, e.g. A",
    )
    parser.add_argument(
        "--contact-cutoff",
        type=float,
        default=5.0,
        help="Heavy-atom distance cutoff in angstroms (default: 5.0)",
    )
    parser.add_argument(
        "--label-count",
        type=int,
        default=15,
        help="Number of nearest contact residues to label directly (default: 15)",
    )
    parser.add_argument(
        "--title",
        default="",
        help="Figure title; defaults to a title derived from the PDB filename",
    )
    parser.add_argument(
        "--outdir",
        type=Path,
        default=Path("prepared_docking"),
        help="Output directory",
    )
    args = parser.parse_args()

    source = args.pdb.resolve()
    if not source.is_file():
        raise SystemExit(f"PDB not found: {source}")

    atoms: list[Atom] = []
    for line in source.read_text(encoding="utf-8", errors="replace").splitlines():
        if line.startswith(("ATOM  ", "HETATM")):
            atoms.append(parse_atom(line))

    ligand_atoms = [
        atom
        for atom in atoms
        if atom.record == "HETATM"
        and atom.residue_name.upper() == args.ligand_resname.upper()
        and atom.element != "H"
    ]
    if not ligand_atoms:
        available = sorted(
            {
                atom.residue_name
                for atom in atoms
                if atom.record == "HETATM" and atom.residue_name not in WATER_RESNAMES
            }
        )
        raise SystemExit(
            f"No ligand atoms found for residue name {args.ligand_resname!r}. "
            f"Available HETATM residue names: {', '.join(available) or 'none'}"
        )

    receptor_atoms = [
        atom
        for atom in atoms
        if atom.record in {"ATOM", "HETATM"}
        and atom.residue_name not in WATER_RESNAMES
        and not (
            atom.record == "HETATM"
            and atom.residue_name.upper() == args.ligand_resname.upper()
        )
        and atom.element != "H"
        and (not args.receptor_chain or atom.chain == args.receptor_chain)
    ]
    if not receptor_atoms:
        raise SystemExit("No receptor atoms found after applying the requested filters.")

    residues: dict[tuple[str, str, str, str], list[Atom]] = {}
    for atom in receptor_atoms:
        key = (atom.chain, atom.residue_number, atom.insertion_code, atom.residue_name)
        residues.setdefault(key, []).append(atom)

    contacts = []
    for key, residue_atoms in residues.items():
        min_distance = min(
            distance(receptor.xyz, ligand.xyz)
            for receptor in residue_atoms
            for ligand in ligand_atoms
        )
        if min_distance <= args.contact_cutoff:
            alpha_carbon = next(
                (atom for atom in residue_atoms if atom.atom_name == "CA"),
                residue_atoms[0],
            )
            contacts.append(
                {
                    "chain": key[0],
                    "residue_number": key[1],
                    "insertion_code": key[2],
                    "residue_name": key[3],
                    "label": residue_label(alpha_carbon),
                    "min_distance_angstrom": round(min_distance, 3),
                    "label_position": {
                        "x": alpha_carbon.xyz[0],
                        "y": alpha_carbon.xyz[1],
                        "z": alpha_carbon.xyz[2],
                    },
                }
            )

    contacts.sort(
        key=lambda item: (
            item["min_distance_angstrom"],
            int(item["residue_number"] or 0),
        )
    )
    if not contacts:
        raise SystemExit(
            f"No receptor residues fall within {args.contact_cutoff:g} Å of the ligand."
        )

    outdir = args.outdir.resolve()
    outdir.mkdir(parents=True, exist_ok=True)
    prepared_pdb = outdir / "complex_prepared.pdb"
    contact_csv = outdir / "contacts.csv"
    config_json = outdir / "viewer_config.json"

    ligand_serials = {atom.serial for atom in ligand_atoms}
    with prepared_pdb.open("w", encoding="utf-8") as handle:
        handle.write(f"REMARK 999 PREPARED FOR VISUALIZATION FROM {source.name}\n")
        for atom in receptor_atoms + ligand_atoms:
            handle.write(atom.line + "\n")
        handle.write("TER\n")
        # Preserve ligand connectivity when the source provides it.
        for line in source.read_text(encoding="utf-8", errors="replace").splitlines():
            if line.startswith("CONECT"):
                serials = {
                    int(field)
                    for field in line[6:].split()
                    if field.strip().isdigit()
                }
                if serials & ligand_serials:
                    handle.write(line.rstrip() + "\n")
        handle.write("END\n")

    with contact_csv.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=[
                "label",
                "chain",
                "residue_name",
                "residue_number",
                "insertion_code",
                "min_distance_angstrom",
            ],
        )
        writer.writeheader()
        for contact in contacts:
            writer.writerow({key: contact[key] for key in writer.fieldnames})

    center = tuple(
        sum(atom.xyz[index] for atom in ligand_atoms) / len(ligand_atoms)
        for index in range(3)
    )
    label_count = max(0, min(args.label_count, len(contacts)))
    config = {
        "title": args.title or f"{source.stem} docking pose",
        "subtitle": (
            f"Ligand {args.ligand_resname} · receptor"
            + (f" chain {args.receptor_chain}" if args.receptor_chain else "")
            + f" · {args.contact_cutoff:g} Å heavy-atom contact cutoff"
        ),
        "pdbFile": prepared_pdb.name,
        "ligandResname": args.ligand_resname,
        "receptorChain": args.receptor_chain,
        "contactCutoff": args.contact_cutoff,
        "ligandCenter": {
            "x": round(center[0], 3),
            "y": round(center[1], 3),
            "z": round(center[2], 3),
        },
        "contacts": contacts,
        "labelCount": label_count,
        "labelResidues": contacts[:label_count],
    }
    config_json.write_text(
        json.dumps(config, ensure_ascii=False, indent=2) + "\n",
        encoding="utf-8",
    )

    template = Path(__file__).resolve().parents[1] / "assets" / "molecular-docking-viewer" / "index.html"
    if not template.is_file():
        raise SystemExit(f"Viewer template not found: {template}")
    shutil.copy2(template, outdir / "index.html")

    print(f"Prepared PDB: {prepared_pdb}")
    print(f"Contacts: {contact_csv}")
    print(f"Viewer config: {config_json}")
    print(f"Viewer: {outdir / 'index.html'}")
    print(f"Contacts within {args.contact_cutoff:g} Å: {len(contacts)}")
    print(f"Direct labels: {label_count}")


if __name__ == "__main__":
    main()
