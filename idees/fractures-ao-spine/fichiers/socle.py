import subprocess,sys
CX,CY=129.5,128.5; DX,DY=74,84; ZT=124.6; H=14; ZB=ZT-H
LAB={'A0':('A0','Fracture mineure','apophyse transverse'),
 'A1':('A1','Tassement','cunéiforme'),
 'A2':('A2','Séparation','« pincer »'),
 'A3':('A3','Burst incomplet','1 plateau + mur post.'),
 'A4':('A4','Burst complet','2 plateaux + mur post.'),
 'B1':('B1','Chance osseuse','bande de tension post.'),
 'B2':('B2','Rupture bande de','tension postérieure'),
 'B3':('B3','Hyperextension','bande de tension ant.'),
 'C':('C','Translation','déplacement / luxation')}
def scad(k):
    code,l1,l2=LAB[k]
    xf=CX+DX/2
    return f'''
$fn=48;
module txt(s,sz,st) text(s,size=sz,font=str("Helvetica:style=",st),halign="left",valign="baseline");
difference(){{
  translate([{CX-DX/2},{CY-DY/2},{ZB}]) minkowski(){{ cube([{DX-8},{DY-8},{H-1.2}]); translate([4,4,0]) cylinder(r=4,h=1.2); }}
  // chanfrein du haut
  translate([{xf},{CY},{ZT}]) rotate([0,45,0]) cube([2,{DY+2},2],center=true);
  // queue d'aronde femelle (ouverte côté mur, fermée devant) + creux de clic
  hull(){{ translate([{CX-DX/2-1},{CY-8},{ZB-0.01}]) cube([{DX-3+1},16,0.01]); translate([{CX-DX/2-1},{CY-11},{ZB+5}]) cube([{DX-3+1},22,0.01]); }}
  translate([{CX+DX/2-12},{CY},{ZB+5}]) sphere(r=1.6);
  multmatrix([[0,0,1,{xf-0.8}],[1,0,0,{CY-DY/2+6}],[0,1,0,{ZB+2.6}]]) linear_extrude(2) txt("{code}",9.2,"Bold");
  multmatrix([[0,0,1,{xf-0.8}],[1,0,0,{CY-DY/2+(30 if len(code)>1 else 22)}],[0,1,0,{ZB+7.4}]]) linear_extrude(2) txt("{l1}",4.1,"Bold");
  multmatrix([[0,0,1,{xf-0.8}],[1,0,0,{CY-DY/2+(30 if len(code)>1 else 22)}],[0,1,0,{ZB+2.6}]]) linear_extrude(2) txt("{l2}",3.5,"Regular");
}}'''
for k in (sys.argv[1:] or LAB):
    open(f'/tmp/socle_{k}.scad','w').write(scad(k))
    r=subprocess.run(['openscad','-o',f'socle_{k}.stl',f'/tmp/socle_{k}.scad'],capture_output=True,text=True)
    print(k,r.returncode,r.stderr.strip().splitlines()[-1:] )
