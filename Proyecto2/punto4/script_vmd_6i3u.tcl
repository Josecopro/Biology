# Script TCL para VMD - Analisis de Sitio Activo 6I3U vs Hongo
# Uso: source script_vmd_6i3u.tcl

puts "Cargando selecciones de sitio activo..."

# Comando 1: Humana - Mutados
set hum_mut [atomselect top "resid 761"]
$hum_mut set name "Humana_Mutado"

# Comando 2: Humana - Conservados
set hum_cons [atomselect top "resid 612 613 634 636 670 682 751 759 762"]
$hum_cons set name "Humana_Conservado"

# Comando 3: Hongo - Mutados
set hon_mut [atomselect top "resid 689"]
$hon_mut set name "Hongo_Mutado"

# Comando 4: Hongo - Conservados
set hon_cons [atomselect top "resid 540 541 562 564 598 610 679 687 690"]
$hon_cons set name "Hongo_Conservado"

puts "Selecciones creadas exitosamente."
puts "Variables disponibles: $hum_mut, $hum_cons, $hon_mut, $hon_cons"
