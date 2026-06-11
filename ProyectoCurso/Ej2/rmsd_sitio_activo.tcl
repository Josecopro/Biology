# Calcula RMSD del sitio activo para estructuras PI3K usando VMD.
#
# Uso:
#   vmd -dispdev text -e rmsd_sitio_activo.tcl
#
# Entradas esperadas en el directorio actual:
# - 4uwh.pdb (referencia)
# - aa_sitio-activo_4UWH.txt (residuos del sitio activo: RESNAME RESID)
# - Estructuras objetivo en formato .pdb; si existe *_sup.pdb se prioriza sobre *.pdb
#
# Salida:
# - rmsd_sitio_activo.out

set ref_code "4uwh"
set ref_chain "A"
set residues_file "aa_sitio-activo_4UWH.txt"
set output_file "rmsd_sitio_activo.out"

proc read_active_site_resids {filename} {
    set fh [open $filename r]
    set resids {}

    while {[gets $fh line] >= 0} {
        set line [string trim $line]
        if {$line eq ""} {
            continue
        }

        if {[regexp -nocase {^resname\s+resid} $line]} {
            continue
        }

        set fields [regexp -all -inline {\S+} $line]
        if {[llength $fields] < 2} {
            continue
        }

        set resid [lindex $fields 1]
        if {[string is integer -strict $resid]} {
            lappend resids $resid
        }
    }

    close $fh
    return [lsort -integer -unique $resids]
}

proc choose_structure_files {ref_code} {
    set best_by_code [dict create]

    foreach f [lsort [glob -nocomplain *.pdb]] {
        set base [file rootname [file tail $f]]

        if {[regexp {^(.*)_sup$} $base -> code]} {

            dict set best_by_code $code $f
        }
    }

    foreach f [lsort [glob -nocomplain *.pdb]] {
        set base [file rootname [file tail $f]]

        if {[regexp {^(.*)_sup$} $base]} {
            continue
        }


        if {![dict exists $best_by_code $base]} {
            dict set best_by_code $base $f
        }
    }

    if {[dict exists $best_by_code $ref_code]} {
        dict unset best_by_code $ref_code
    }

    return $best_by_code
}

proc common_atom_coords {ref_molid tgt_molid seltext} {
    set ref_all [atomselect $ref_molid $seltext]
    set tgt_all [atomselect $tgt_molid $seltext]

    set ref_n [$ref_all num]
    set tgt_n [$tgt_all num]

    set ref_resid [$ref_all get resid]
    set ref_name [$ref_all get name]
    set ref_xyz [$ref_all get {x y z}]

    set tgt_resid [$tgt_all get resid]
    set tgt_name [$tgt_all get name]
    set tgt_xyz [$tgt_all get {x y z}]

    set tgt_xyz_by_key [dict create]
    foreach resid $tgt_resid aname $tgt_name xyz $tgt_xyz {
        set key "$resid:$aname"
        dict set tgt_xyz_by_key $key $xyz
    }

    set ref_common_xyz {}
    set tgt_common_xyz {}
    foreach resid $ref_resid aname $ref_name xyz $ref_xyz {
        set key "$resid:$aname"
        if {[dict exists $tgt_xyz_by_key $key]} {
            lappend ref_common_xyz $xyz
            lappend tgt_common_xyz [dict get $tgt_xyz_by_key $key]
        }
    }

    $ref_all delete
    $tgt_all delete

    set common_n [llength $ref_common_xyz]
    return [list $ref_common_xyz $tgt_common_xyz $ref_n $tgt_n $common_n]
}

proc rmsd_from_xyz_lists {xyz1 xyz2} {
    set n [llength $xyz1]

    set sumsq 0.0
    foreach a $xyz1 b $xyz2 {
        lassign $a x1 y1 z1
        lassign $b x2 y2 z2

        set dx [expr {$x1 - $x2}]
        set dy [expr {$y1 - $y2}]
        set dz [expr {$z1 - $z2}]

        set sumsq [expr {$sumsq + ($dx*$dx + $dy*$dy + $dz*$dz)}]
    }

    return [format "%.5f" [expr {sqrt($sumsq / $n)}]]
}


set resid_list [join $active_resids " "]

set sel_backbone "protein and chain $ref_chain and resid $resid_list and name N CA C O"
set sel_sidechain "protein and chain $ref_chain and resid $resid_list and sidechain"

mol new "$ref_code.pdb" type pdb waitfor all
set ref_molid [molinfo top]

set targets [choose_structure_files $ref_code]
set target_codes [lsort [dict keys $targets]]

set out [open $output_file w]
puts $out "# Referencia: $ref_code.pdb  (chain $ref_chain)"
puts $out "# Residuos sitio activo: $resid_list"
puts $out "# Seleccion backbone: $sel_backbone"
puts $out "# Seleccion sidechain: $sel_sidechain"
puts $out "#"
puts $out "Estructura\tArchivo\tRMSD_backbone\tN_backbone\tRMSD_sidechain\tN_sidechain"

foreach code $target_codes {
    set f [dict get $targets $code]
    mol new $f type pdb waitfor all
    set tgt_molid [molinfo top]

    lassign [common_atom_coords $ref_molid $tgt_molid $sel_backbone] ref_bb_xyz tgt_bb_xyz ref_bb_n tgt_bb_n bb_common_n
    set bb_rmsd [rmsd_from_xyz_lists $tgt_bb_xyz $ref_bb_xyz]

    lassign [common_atom_coords $ref_molid $tgt_molid $sel_sidechain] ref_sc_xyz tgt_sc_xyz ref_sc_n tgt_sc_n sc_common_n
    set sc_rmsd [rmsd_from_xyz_lists $tgt_sc_xyz $ref_sc_xyz]

    puts $out "$code\t$f\t$bb_rmsd\t$bb_common_n\t$sc_rmsd\t$sc_common_n"

    mol delete $tgt_molid
}

close $out
mol delete $ref_molid

puts "Listo. Se escribio $output_file"
exit
