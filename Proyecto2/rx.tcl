mol new "7RSJ.pdb"

set sel [atomselect top "name CA and same residue as (protein and within 5 of resname 7IH)"]

set file [open "aa_sitio-activo_7RSJ.txt" w]

set resnames [$sel get resname]
set resids [$sel get resid]

puts $file "RESNAME\tRESID\n"

foreach name $resnames id $resids {
	puts $file "$name\t$id"
}

close $file
$sel delete

puts "Listo"
