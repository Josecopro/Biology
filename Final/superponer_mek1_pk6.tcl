# Superposición estructural: MEK1 (3VVH) vs PK6 (8U2O)
# Uso: vmd -dispdev text -e superponer_mek1_pk6.tcl

set pdbdir_mek "/home/josecoprolovespenguins/Documents/Biology/Final/pdb_mek1"
set pdbdir_par "/home/josecoprolovespenguins/Documents/Biology/Final"

set inputfile [open /home/josecoprolovespenguins/Documents/Biology/Final/superposicion.input r]
set outfile   [open /home/josecoprolovespenguins/Documents/Biology/Final/superposicion_rmsd.out w]

# Leer número de archivos
gets $inputfile line
set nfiles [lindex $line 1]

# Leer datos de la referencia
gets $inputfile line
set pdbref [lindex $line 0]
set chainref [lindex $line 1]
set sref1 [lindex $line 2]
set sref2 [lindex $line 3]
set sref3 [lindex $line 4]
set sref4 [lindex $line 5]
set sref5 [lindex $line 6]

puts "*** Superposición MEK1 (3VVH) vs PK6 (8U2O) ***"
puts "Referencia: ${pdbref}, cadena ${chainref}"
puts "Segmentos: $sref1 $sref2 $sref3 $sref4 $sref5"

# Cargar estructura de referencia (MEK1 3VVH)
mol new "${pdbdir_mek}/${pdbref}.pdb"
set ref_molid [molinfo top get id]
set sel_prot_ref [atomselect $ref_molid "protein and name CA and chain ${chainref}"]

# Obtener secuencia de la referencia como string de 1 letra
set ref_names [$sel_prot_ref get resname]
set ref_resids [$sel_prot_ref get resid]
set ref_seq ""
foreach rn $ref_names {
    set aa3 [string toupper $rn]
    switch -exact $aa3 {
        ALA {append ref_seq "A"} ARG {append ref_seq "R"} ASN {append ref_seq "N"}
        ASP {append ref_seq "D"} CYS {append ref_seq "C"} GLN {append ref_seq "Q"}
        GLU {append ref_seq "E"} GLY {append ref_seq "G"} HIS {append ref_seq "H"}
        ILE {append ref_seq "I"} LEU {append ref_seq "L"} LYS {append ref_seq "K"}
        MET {append ref_seq "M"} PHE {append ref_seq "F"} PRO {append ref_seq "P"}
        SER {append ref_seq "S"} THR {append ref_seq "T"} TRP {append ref_seq "W"}
        TYR {append ref_seq "Y"} VAL {append ref_seq "V"}
        default {append ref_seq "X"}
    }
}

# Encontrar segmentos en la referencia
set ref_sel_residues {}
foreach seg [list $sref1 $sref2 $sref3 $sref4 $sref5] {
    set seglen [string length $seg]
    set pos [string first $seg $ref_seq]
    if {$pos >= 0} {
        for {set j 0} {$j < $seglen} {incr j} {
            lappend ref_sel_residues [lindex $ref_resids [expr {$pos + $j}]]
        }
        puts "  Ref segmento $seg: res [lindex $ref_resids $pos]-[lindex $ref_resids [expr {$pos + $seglen - 1}]]"
    } else {
        puts "  ERROR: segmento $seg no encontrado en referencia!"
    }
}

set ref_sel [atomselect $ref_molid "protein and name CA and chain ${chainref} and resid $ref_sel_residues"]
puts "  Átomos de referencia: [$ref_sel num]"

# Procesar PK6 (8U2O)
gets $inputfile line
set pdbtgt [lindex $line 0]
set chaintgt [lindex $line 1]
set stgt1 [lindex $line 2]
set stgt2 [lindex $line 3]
set stgt3 [lindex $line 4]
set stgt4 [lindex $line 5]
set stgt5 [lindex $line 6]

puts "\nSuperponiendo ${pdbtgt} (cadena ${chaintgt}) sobre ${pdbref}..."

# Cargar PK6
mol new "${pdbdir_par}/${pdbtgt}.pdb"
set tgt_molid [molinfo top get id]
set sel_prot_tgt [atomselect $tgt_molid "protein and name CA and chain ${chaintgt}"]

# Obtener secuencia del target
set tgt_names [$sel_prot_tgt get resname]
set tgt_resids [$sel_prot_tgt get resid]
set tgt_seq ""
foreach rn $tgt_names {
    set aa3 [string toupper $rn]
    switch -exact $aa3 {
        ALA {append tgt_seq "A"} ARG {append tgt_seq "R"} ASN {append tgt_seq "N"}
        ASP {append tgt_seq "D"} CYS {append tgt_seq "C"} GLN {append tgt_seq "Q"}
        GLU {append tgt_seq "E"} GLY {append tgt_seq "G"} HIS {append tgt_seq "H"}
        ILE {append tgt_seq "I"} LEU {append tgt_seq "L"} LYS {append tgt_seq "K"}
        MET {append tgt_seq "M"} PHE {append tgt_seq "F"} PRO {append tgt_seq "P"}
        SER {append tgt_seq "S"} THR {append tgt_seq "T"} TRP {append tgt_seq "W"}
        TYR {append tgt_seq "Y"} VAL {append tgt_seq "V"}
        default {append tgt_seq "X"}
    }
}

# Encontrar segmentos en el target
set tgt_sel_residues {}
foreach seg [list $stgt1 $stgt2 $stgt3 $stgt4 $stgt5] {
    set seglen [string length $seg]
    set pos [string first $seg $tgt_seq]
    if {$pos >= 0} {
        for {set j 0} {$j < $seglen} {incr j} {
            lappend tgt_sel_residues [lindex $tgt_resids [expr {$pos + $j}]]
        }
        puts "  Tgt segmento $seg: res [lindex $tgt_resids $pos]-[lindex $tgt_resids [expr {$pos + $seglen - 1}]]"
    } else {
        puts "  ERROR: segmento $seg no encontrado en target!"
    }
}

set tgt_sel [atomselect $tgt_molid "protein and name CA and chain ${chaintgt} and resid $tgt_sel_residues"]
puts "  Átomos target: [$tgt_sel num]"

# Superponer
set transform [measure fit $tgt_sel $ref_sel]
set move_all [atomselect $tgt_molid "all"]
$move_all move $transform

# Calcular RMSD
set rmsd [measure rmsd $tgt_sel $ref_sel]
puts "\n  RMSD (${pdbtgt} vs ${pdbref}): ${rmsd} Angstrom"
puts $outfile "${pdbtgt}_${chaintgt}  ${rmsd}"

# Guardar estructura superpuesta
$move_all writepdb "${pdbdir_par}/${pdbtgt}_sup.pdb"
puts "  Guardado: ${pdbtgt}_sup.pdb"

mol delete $tgt_molid
mol delete $ref_molid

close $inputfile
close $outfile
puts "\n*** Superposición completada ***"
puts "RMSD: ${rmsd} Angstrom"
exit
