
# Paleta de ColorID para evitar errores cuando hay muchas moleculas.
set colorPalette {0 1 3 4 5 6 7 8 9 10 11 12}
set nColors [llength $colorPalette]

# Obtiene los IDs reales de moleculas cargadas (mas robusto que 0..num-1).
set molids [molinfo list]
set idx 0

foreach molid $molids {

  # Delete any previous representations.
  set numRep [molinfo $molid get numreps]
  for {set j 0} {$j < $numRep} {incr j} {
    mol delrep [expr {$numRep - 1 - $j}] $molid
  }

  # Color cíclico por molécula.
  set colorID [lindex $colorPalette [expr {$idx % $nColors}]]

  # Representacion 1: proteina (solo backbone) en Lines.
  set repBackbone [molinfo $molid get numreps]
  mol representation Lines 2.0
  mol color ColorID $colorID
  mol selection "protein and backbone"
  mol addrep $molid
  mol showrep $molid $repBackbone on

  # Representacion 2: inhibidor en Licorice.
  set repLigand [molinfo $molid get numreps]
  mol representation Licorice 0.3
  mol color ColorID $colorID
  mol selection "hetero and not water and not (resname JXM)"
  mol addrep $molid
  mol showrep $molid $repLigand on

  incr idx
}
