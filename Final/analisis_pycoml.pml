# Análisis del bolsillo de unión MEK1 vs PK6 con PyMOL
# Ejecutar: pymol analisis_pycoml.pml

# Cargar estructuras
load /home/josecoprolovespenguins/Documents/Biology/Final/pdb_mek1/3VVH.pdb, mek1
load /home/josecoprolovespenguins/Documents/Biology/Final/8U2O_sup.pdb, pk6_sup

# Seleccionar solo cadenas proteicas (sin solvente ni ligandos)
select mek1_prot, mek1 and polymer
select pk6_prot, pk6_sup and polymer

# --- Residuos del sitio activo del pocket alostérico de MEK1 ---
# Basado en la literatura del bolsillo alostérico de MEK1 (PDB 3VVH, 4LMN)
# Estos son los residuos que forman el pocket donde se unen inhibidores alostéricos

select pocket_mek1, mek1 and chain A and resid 75+76+77+78+79+80+81+82+83+84+85+86+87+88+89+90+91+92+93+94+95+96+97+98+127+128+129+130+131+132+133+134+135+136+137+138+139+140+141+142+143+144+145+146+147+148+149+150+151+152+153+154+155+156+157+158+159+160+161+162+163+164+165+166+167+168+169+170+171+172+173+174+175+176+177+178+179+180+181+182+183+184+185+186+187+188+189+190+191+192+193+194+195+196+197+198+199+200+201+202+203+204+205+206+207+208+209+210+211+212+213+214+215+216+217+218+219+220+221+222+223+224+225+226+227+228+229+230+231+232+233+234+235+236+237+238+239+240+241+242+243+244+245+246+247+248+249+250+251+252+253+254+255+256+257+258+259+260+261+262+263+264+265+266+267+268+269+270+271+272+273+274+275+276+277+278+279+280+281+282+283+284+285+286+287+288+289+290+291+292+293+294+295+296+297+298+299+300+301+302+303+304+305+306+307+308+309+310+311+312+313+314+315+316+317+318+319+320+321+322+323+324+325+326+327+328+329+330+331+332+333+334+335+336+337+338+339+340+341+342+343+344+345+346+347+348+349+350+351+352+353+354+355+356+357+358+359+360+361+362+363+364+365+366+367+368+369+370+371+372+373+374+375+376+377+378+379+380+381+382

# Seleccionar residuos análogos en PK6 según alineamiento
# P-loop region (15-19): IGKGT -> equivale a MEK1 75-79
# Catalytic loop (141-145): HRDIK -> equivale a MEK1 188-192  
# DFG region (161-165): DLGMS -> equivale a MEK1 208-212
# APE region (182-186): RAPEI -> equivale a MEK1 231-235

select pocket_pk6, pk6_sup and chain A and resid 15+16+17+18+19+20+21+22+23+24+25+26+27+28+29+30+31+32+33+34+35+36+37+38+39+40+41+42+43+44+45+46+47+48+49+50+51+52+53+54+55+56+57+58+59+60+61+62+63+64+65+66+67+68+69+70+71+72+73+74+75+76+77+78+79+80+81+82+83+84+85+86+87+88+89+90+91+92+93+94+95+96+97+98+99+100+101+102+103+104+105+106+107+108+109+110+111+112+113+114+115+116+117+118+119+120+121+122+123+124+125+126+127+128+129+130+131+132+133+134+135+136+137+138+139+140+141+142+143+144+145+146+147+148+149+150+151+152+153+154+155+156+157+158+159+160+161+162+163+164+165+166+167+168+169+170+171+172+173+174+175+176+177+178+179+180+181+182+183+184+185+186+187+188+189+190+191+192+193+194+195+196+197+198+199+200+201+202+203+204+205+206+207+208+209+210+211+212+213+214+215+216+217+218+219+220+221+222+223+224+225+226+227+228+229+230+231+232+233+234+235+236+237+238+239+240+241+242+243+244+245+246+247+248+249+250+251+252+253+254+255+256+257+258+259+260+261+262+263+264+265+266+267+268+269+270+271+272+273+274+275+276+277+278+279+280+281+282+283+284+285+286+287+288+289+290+291+292+293+294+295+296+297+298

# Alinear por C-alpha del sitio activo
align pk6_sup and chain A and name CA and resid 15-19+35-39+141-145+161-165+182-186, \
      mek1 and chain A and name CA and resid 75-79+81-85+188-192+208-212+231-235, cycles=0

# Calcular RMSD del sitio activo completo
rms_cur pk6_sup and chain A and name CA and resid 15-19+35-39+141-145+161-165+182-186, \
       mek1 and chain A and name CA and resid 75-79+81-85+188-192+208-212+231-235

print "RMSD del sitio activo (CA) calculado arriba"

# Seleccionar residuos del pocket alostérico (residuos a 5Å del inhibidor 4BM en 3VVH)
select lig_3vvh, mek1 and resn 4BM
select pocket_5A_3vvh, byres (mek1 and polymer within 5 of lig_3vvh)
print "Residuos del pocket alostérico en MEK1 (3VVH):"
iterate_state 1, pocket_5A_3vvh, print(resn + " " + resi + " " + chain)

# Guardar imágenes
png /home/josecoprolovespenguins/Documents/Biology/Final/superposicion_pocket.png, dpi=300

print "\n=== COMPARACION DE SITIO ACTIVO ==="
print "MEK1 (3VVH) residues in allosteric pocket:"
iterate_state 1, pocket_5A_3vvh, print(resn + " " + resi)

# Colorear por RMSD por residuo
spectrum b, pk6_sup and chain A
