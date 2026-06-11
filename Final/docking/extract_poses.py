import os

docking_dir = "/home/josecoprolovespenguins/Documents/Biology/Final/docking"
ligands = ["cobimetinib", "pd0325901"]

for lig in ligands:
    infile = os.path.join(docking_dir, f"{lig}_vina_out.pdbqt")
    outfile = os.path.join(docking_dir, f"{lig}_pose1.pdb")
    
    with open(infile) as f:
        lines = f.readlines()
    
    start = None
    for i, l in enumerate(lines):
        if l.startswith("MODEL") and "1" in l.strip().split():
            start = i
            break
    
    if start is None:
        print(f"ERROR: MODEL 1 not found in {infile}")
        continue
    
    out = []
    for l in lines[start+1:]:
        if l.startswith("ENDMDL") or l.startswith("MODEL"):
            break
        if l.startswith("HETATM") or l.startswith("ATOM"):
            out.append(l[:66] + "\n")
    
    out.append("END\n")
    with open(outfile, "w") as f:
        f.writelines(out)
    print(f"{lig}: {len(out)} lines -> {outfile}")

print("Done")
