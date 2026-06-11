
#definir selecciones
set hum_mut [atomselect top "resid 761"]
$hum_mut set name "Humana_Mutado"

set hum_cons [atomselect top "resid 612 613 634 636 670 682 751 759 762"]
$hum_cons set name "Humana_Conservado"

set hon_mut [atomselect top "resid 689"]
$hon_mut set name "Hongo_Mutado"

set hon_cons [atomselect top "resid 540 541 562 564 598 610 679 687 690"]
$hon_cons set name "Hongo_Conservado"

# hacer Visualizacion
# mol delrep 0 top 

#Estilo para Conservados
mol selection "name Humana_Conservado Hongo_Conservado"
mol representation Licorice 0.3 12.0 12.0
mol color ColorID 7
mol addrep top

#estilo para Mutado
mol selection "name Humana_Mutado Hongo_Mutado"
mol representation Licorice 0.4 12.0 12.0
mol color ColorID 1
mol addrep top

# Estilo para el resto de la proteina ocn cartoon
mol selection "protein"
mol representation NewCartoon 0.3 10.0 4.1 0
mol color ColorID 2
mol addrep top

