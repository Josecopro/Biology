with open("/home/josecoprolovespenguins/Documents/Biology/Final/docking/trametinib_vina_out.pdbqt") as f:
    lines = f.readlines()

start = None
for i, l in enumerate(lines):
    if l.startswith("MODEL") and "1" in l.strip().split():
        start = i
        break

if start is None:
    raise RuntimeError("MODEL 1 not found")

out = []
for l in lines[start+1:]:
    if l.startswith("ENDMDL") or l.startswith("MODEL"):
        break
    if l.startswith("HETATM") or l.startswith("ATOM"):
        out.append(l[:66] + "\n")

out.append("END\n")
with open("/home/josecoprolovespenguins/Documents/Biology/Final/docking/trametinib_pose1.pdb", "w") as f:
    f.writelines(out)
print(f"Done: {len(out)} lines")
