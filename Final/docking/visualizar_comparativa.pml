# Comparativa: 3 inhibidores dockeados en PK6 + MEK1 humano
bg_color black
set antialias, 2
set ray_opaque_background, 0

# --- CARGAR ESTRUCTURAS ---
load /home/josecoprolovespenguins/Documents/Biology/Final/docking/pk6_protein.pdb, pk6
load /home/josecoprolovespenguins/Documents/Biology/Final/docking/trametinib_pose1.pdb, trametinib
load /home/josecoprolovespenguins/Documents/Biology/Final/docking/cobimetinib_pose1.pdb, cobimetinib
load /home/josecoprolovespenguins/Documents/Biology/Final/docking/pd0325901_pose1.pdb, pd0325901
load /home/josecoprolovespenguins/Documents/Biology/Final/pdb_mek1/7JUR.pdb, mek1
remove solvent
remove /mek1///HOH
remove /mek1///ANP
remove /mek1///MG
select trametinib_mek1, /mek1///QOM

# --- ALINEAR ---
align mek1, pk6, cycles=0

# --- ESTILOS ---
color grey40, pk6
show cartoon, pk6
set cartoon_transparency, 0.2, pk6
color palecyan, mek1
show cartoon, mek1
set cartoon_transparency, 0.5, mek1
disable mek1

# color ligands
color marine, trametinib
color green, cobimetinib
color orange, pd0325901
color magenta, trametinib_mek1
show sticks, trametinib
show sticks, cobimetinib
show sticks, pd0325901
show sticks, trametinib_mek1

# sitio activo PK6
select sitio, byres pk6 within 5 of trametinib
show sticks, sitio
color yellow, sitio

# zoom general
orient trametinib + cobimetinib + pd0325901
zoom trametinib + cobimetinib + pd0325901, 12

# ===== IMAGEN 1: Solo Trametinib dockeado =====
hide sticks, cobimetinib
hide sticks, pd0325901
hide sticks, trametinib_mek1
show sticks, trametinib
show sticks, sitio
orient trametinib
zoom trametinib, 10
save /home/josecoprolovespenguins/Documents/Biology/Final/docking/comp_trametinib.png

# ===== IMAGEN 2: Solo Cobimetinib dockeado =====
hide sticks, trametinib
show sticks, cobimetinib
show sticks, sitio
orient cobimetinib
zoom cobimetinib, 10
save /home/josecoprolovespenguins/Documents/Biology/Final/docking/comp_cobimetinib.png

# ===== IMAGEN 3: Solo PD-0325901 dockeado =====
hide sticks, cobimetinib
show sticks, pd0325901
show sticks, sitio
orient pd0325901
zoom pd0325901, 10
save /home/josecoprolovespenguins/Documents/Biology/Final/docking/comp_pd0325901.png

# ===== IMAGEN 4: Trametinib PK6 vs MEK1 superpuesto =====
show sticks, trametinib
show sticks, trametinib_mek1
hide sticks, pd0325901
enable mek1
orient trametinib + trametinib_mek1
zoom trametinib + trametinib_mek1, 10
save /home/josecoprolovespenguins/Documents/Biology/Final/docking/comp_trametinib_vs_mek1.png
disable mek1

# ===== IMAGEN 5: Los 3 inhibidores en PK6 =====
show sticks, trametinib
show sticks, cobimetinib
show sticks, pd0325901
hide sticks, trametinib_mek1
orient trametinib + cobimetinib + pd0325901
zoom trametinib + cobimetinib + pd0325901, 10
save /home/josecoprolovespenguins/Documents/Biology/Final/docking/comp_todos_inhibidores.png

print "OK - 5 imagenes guardadas"
