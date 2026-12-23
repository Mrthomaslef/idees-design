$fn=40;
module t(s,sz,st,y) translate([85,y,4]) linear_extrude(1) text(s,size=sz,font=str("Helvetica:style=",st),halign="center",valign="baseline");
difference(){
  minkowski(){ cube([164,54,3]); translate([3,3,0]) cylinder(r=3,h=1); }
  for(x=[12,158]) { translate([x,30,-1]) cylinder(d=4.2,h=10); translate([x,30,1.6]) cylinder(d1=4.2,d2=8.6,h=2.41); }
}
t("CLASSIFICATION AO SPINE",8,"Bold",42);
t("Fractures du rachis thoracolombaire · Vaccaro et al., 2013",3.6,"Regular",32);
t("A  Compression du corps vertébral",4.2,"Bold",21);
t("B  Rupture de la bande de tension      C  Translation",4.2,"Bold",12);
t("Modèles grandeur nature L1-L2 (scanner) · fragments détachables du mur",3,"Regular",4.5);
