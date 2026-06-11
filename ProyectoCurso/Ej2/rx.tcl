mol new "4uwh.pdb"

set sel [atomselect top "name CA and same residue as (protein and within 5 of resname JXM)"]

set file [open "aa_sitio-activo_4UWH.txt" w]

set resnames [$sel get resname]
set resids [$sel get resid]

puts $file "RESNAME\tRESID\n"

foreach name $resnames id $resids {
	puts $file "$name\t$id"
}

close $file
$sel delete

puts "Listo"
