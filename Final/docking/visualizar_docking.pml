# PyMOL script: MEK1 humano (7JUR con Trametinib) vs PK6 (docking)
bg_color black
load /home/josecoprolovespenguins/Documents/Biology/Final/docking/pk6_protein.pdb, pk6
load /home/josecoprolovespenguins/Documents/Biology/Final/docking/trametinib_pose1.pdb, trametinib_pk6
load /home/josecoprolovespenguins/Documents/Biology/Final/pdb_mek1/7JUR.pdb, mek1_humano

remove solvent
remove /mek1_humano///HOH
remove /mek1_humano///ANP
remove /mek1_humano///MG

# Extraer Trametinib cristalografico de 7JUR (QOM)
select trametinib_mek1, /mek1_humano///QOM

# Colorear proteina PK6
color grey70, pk6
show cartoon, pk6
set cartoon_color, grey80, pk6

# Colorear MEK1 humano
color palecyan, mek1_humano
show cartoon, mek1_humano
set cartoon_color, palecyan, mek1_humano

# Ligandos en sticks
show sticks, trametinib_pk6
show sticks, trametinib_mek1
util.cbag trametinib_pk6
util.cpink trametinib_mek1

# Residuos del sitio activo a 5A
select pk6_sitio, byres pk6 within 5 of trametinib_pk6
select mek1_sitio, byres mek1_humano within 5 of trametinib_mek1
show sticks, pk6_sitio
show sticks, mek1_sitio
color yellow, pk6_sitio
color orange, mek1_sitio

# Vistas divididas: lado a lado
set_viewport, 1600, 700

# Vista 1: PK6 + Trametinib dockeado
orient pk6
zoom pk6, 15
save /home/josecoprolovespenguins/Documents/Biology/Final/docking/vista_pk6.png

# Vista 2: MEK1 humano + Trametinib
orient mek1_humano
zoom mek1_humano, 15
save /home/josecoprolovespenguins/Documents/Biology/Final/docking/vista_mek1.png

# Vista comparativa: superponer usando alineamiento (opcional)
align mek1_humano, pk6, cycles=0
orient trametinib_pk6 + trametinib_mek1
zoom trametinib_pk6 + trametinib_mek1, 12
save /home/josecoprolovespenguins/Documents/Biology/Final/docking/vista_comparativa.png

print "Visualizacion completada"
