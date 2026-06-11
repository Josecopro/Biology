"""
Fase 5: Preparar archivos para AutoDock Vina
"""
import sys, os, warnings
warnings.filterwarnings('ignore')
from Bio.PDB import PDBParser, PDBIO, Select

output = "/home/josecoprolovespenguins/Documents/Biology/Final/docking"
os.makedirs(output, exist_ok=True)

class ProteinSelect(Select):
    def accept_residue(self, residue):
        rid = residue.get_id()
        # Keep standard residues and V3O ligand
        if rid[0] == " ":
            return True
        if rid[0] == "H_" and residue.get_resname().strip() == "V3O":
            return True
        return False
    
    def accept_atom(self, atom):
        # Skip alternate conformations (use A or first)
        if atom.get_altloc() in (" ", "A"):
            return True
        return False

parser = PDBParser(QUIET=True)

# ─── 1. Preparar receptor PK6 (8U2O) ──────────────────────────────
print("=== Preparando receptor PK6 (8U2O) ===", flush=True)
struct = parser.get_structure("8U2O", "/home/josecoprolovespenguins/Documents/Biology/Final/8U2O.pdb")
io = PDBIO()
io.set_structure(struct)
pdb_out = os.path.join(output, "pk6_protein.pdb")
io.save(pdb_out, select=ProteinSelect())
print(f"  Guardado: {pdb_out}", flush=True)

# ─── 2. Extraer ligandos ──────────────────────────
def extract_ligand(pdb_path, het_code, out_path):
    struct = parser.get_structure("tmp", pdb_path)
    io = PDBIO()
    io.set_structure(struct)
    
    class LigSelect(Select):
        def accept_residue(self, residue):
            rid = residue.get_id()
            return rid[0] == "H_" and residue.get_resname().strip() == het_code
        def accept_atom(self, atom):
            return atom.get_altloc() in (" ", "A")
    
    io.save(out_path, select=LigSelect())
    return os.path.getsize(out_path) > 0 if os.path.exists(out_path) else False

print("\n=== Extrayendo ligandos ===", flush=True)

pairs = [
    ("trametinib", "7JUR", "QOM"),
    ("cobimetinib", "4LMN", "EUI"),
]

for name, pdb_id, het in pairs:
    pdb_path = f"/home/josecoprolovespenguins/Documents/Biology/Final/pdb_mek1/{pdb_id}.pdb"
    out = os.path.join(output, f"{name}.pdb")
    ok = extract_ligand(pdb_path, het, out)
    print(f"  {name} ({het}): {'OK' if ok else 'NO ENCONTRADO'}", flush=True)

# PD-0325901 de 3VVH
extract_ligand("/home/josecoprolovespenguins/Documents/Biology/Final/pdb_mek1/3VVH.pdb", "4BM",
               os.path.join(output, "pd0325901.pdb"))
print(f"  PD-0325901 (4BM) extraido", flush=True)

print("\nAHORA: Preparar .pdbqt con:", flush=True)
print("  prepare_receptor4 -r pk6_protein.pdb -o pk6_protein.pdbqt -A hydrogens", flush=True)
print("  prepare_ligand4 -l trametinib.pdb -o trametinib.pdbqt", flush=True)
print("  prepare_ligand4 -l cobimetinib.pdb -o cobimetinib.pdbqt", flush=True)
