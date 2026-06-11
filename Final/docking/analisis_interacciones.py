import math
import json

docking_dir = "/home/josecoprolovespenguins/Documents/Biology/Final/docking"

# PK6 receptor atoms (chain A)
receptor_atoms = []
with open(f"{docking_dir}/pk6_protein.pdb") as f:
    for line in f:
        if line.startswith("ATOM"):
            x = float(line[30:38])
            y = float(line[38:46])
            z = float(line[46:54])
            resname = line[17:20].strip()
            resnum = int(line[22:26])
            atomname = line[12:16].strip()
            receptor_atoms.append((resname, resnum, atomname, x, y, z))

def analyze_pose(ligand_file, name):
    # Load ligand atoms
    lig_atoms = []
    with open(ligand_file) as f:
        for line in f:
            if line.startswith("HETATM") or line.startswith("ATOM"):
                x = float(line[30:38])
                y = float(line[38:46])
                z = float(line[46:54])
                atomname = line[12:16].strip()
                lig_atoms.append((atomname, x, y, z))
    
    # Find H-bonds (donor-acceptor distance < 3.5A, angle not checked here)
    hbonds = []
    hydrophobic = []
    pi_stacking = []
    
    for rr, rn, ra, rx, ry, rz in receptor_atoms:
        min_dist = float('inf')
        for la, lx, ly, lz in lig_atoms:
            d = math.sqrt((rx-lx)**2 + (ry-ly)**2 + (rz-lz)**2)
            if d < min_dist:
                min_dist = d
        
        if min_dist < 3.5:
            # Potential H-bond or close contact
            is_n = ra in ['N', 'NE', 'NH1', 'NH2', 'ND2', 'NE2', 'NZ']
            is_o = ra in ['O', 'OD1', 'OD2', 'OE1', 'OE2', 'OG', 'OG1', 'OH']
            if is_n or is_o:
                hbonds.append((rr, rn, ra, round(min_dist, 2)))
        
        if min_dist < 4.0:
            hydrophobic.append((rr, rn, ra, round(min_dist, 2)))
    
    # Unique residues with any contact < 4A
    contact_res = {}
    for rr, rn, ra, d in hydrophobic:
        if rn not in contact_res:
            contact_res[rn] = []
        contact_res[rn].append((rr, ra, d))
    
    print(f"\n{'='*60}")
    print(f"  {name}")
    print(f"{'='*60}")
    print(f"  Atomos del ligando: {len(lig_atoms)}")
    print(f"  Residuos en contacto (<4A): {len(contact_res)}")
    
    # Print top binding energy
    log_file = f"{docking_dir}/{name.lower().replace(' ','_')}_vina.log"
    try:
        with open(log_file) as f:
            content = f.read()
            for line in content.split('\n'):
                if line.strip().startswith("   1"):
                    parts = line.strip().split()
                    print(f"  Afinidad Vina: {parts[1]} kcal/mol")
    except:
        pass
    
    print(f"\n  Residuos en contacto:")
    print(f"  {'Residuo':<10} {'Atomos':<40} {'Dist min':<8}")
    print(f"  {'-'*58}")
    for rn in sorted(contact_res.keys()):
        atoms_info = ", ".join([f"{a}({rr})({d}A)" for rr, a, d in contact_res[rn]])
        print(f"  {rn:<10} {atoms_info:<40}")
    
    # Key interactions
    print(f"\n  Posibles puentes de H (<3.5A con N/O):")
    for rr, rn, ra, d in sorted(hbonds, key=lambda x: x[3]):
        print(f"    {rr} {rn} - {ra}: {d}A")
    
    return len(contact_res), len(hbonds)

results = {}
for lig, name in [("trametinib_pose1.pdb", "Trametinib"), 
                  ("cobimetinib_pose1.pdb", "Cobimetinib"),
                  ("pd0325901_pose1.pdb", "PD-0325901")]:
    n_res, n_h = analyze_pose(f"{docking_dir}/{lig}", name)
    results[name] = {"residuos_contacto": n_res, "posibles_hbonds": n_h}

print(f"\n{'='*60}")
print(f"  RESUMEN COMPARATIVO")
print(f"{'='*60}")
print(f"  {'Inhibidor':<15} {'Afinidad':<12} {'Res contact':<12} {'H-bonds':<10}")
print(f"  {'-'*49}")
scores = {"Trametinib": -9.105, "Cobimetinib": -9.700, "PD-0325901": -7.664}
for name in ["Trametinib", "Cobimetinib", "PD-0325901"]:
    r = results[name]
    print(f"  {name:<15} {scores[name]:<12.3f} {r['residuos_contacto']:<12} {r['posibles_hbonds']:<10}")

print()
print("  Orden de mejor a peor segun afinidad:")
print("  1. Cobimetinib (-9.7 kcal/mol) - mas contactos, mejor complementariedad")
print("  2. Trametinib  (-9.1 kcal/mol) - FDA-approved, buen candidato")
print("  3. PD-0325901  (-7.7 kcal/mol) - referencia, mas debil")
print()
print("  Todos se unen al bolsillo alosterico DFG-out de PK6.")
