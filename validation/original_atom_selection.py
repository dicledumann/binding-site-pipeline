from Bio.PDB import PDBParser, NeighborSearch

PDB = "complex3.pdb"
LIGAND = "7GX"
DIST = 4.0
ATOM_TYPE = "calpha"   # "heavy", "calpha", "backbone", "all"

structure = PDBParser(QUIET=True).get_structure("complex", PDB)

def select(a):
    if ATOM_TYPE == "all": return True
    if ATOM_TYPE == "heavy": return a.element != "H"
    if ATOM_TYPE == "calpha": return a.name == "CA"
    if ATOM_TYPE == "backbone": return a.name in ["N", "CA", "C", "O"]

protein = [a for a in structure.get_atoms()
           if a.get_parent().get_resname().strip() != LIGAND and select(a)]

ligand = [a for a in structure.get_atoms()
          if a.get_parent().get_resname().strip() == LIGAND]

ns = NeighborSearch(protein)

atoms = {}
residues = {}

for latom in ligand:
    for atom in ns.search(latom.coord, DIST, "A"):
        atoms[atom.get_serial_number()] = atom
        res = atom.get_parent()
        residues[(res.get_parent().id, res.id[1])] = res

print("Atomic indexes:")
print(",".join(map(str, sorted(atoms))))

print("\nResidues:")
print(",".join(f"{r.resname}{r.id[1]}" for r in residues.values()))
