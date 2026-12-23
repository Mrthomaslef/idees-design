$fn=40;
CX=129.5; CY=128.5; DX=74; XW=86.5; W=86;
module cs_hole(y,z){ translate([XW-6,y,z]) rotate([0,90,0]) cylinder(d=4.2,h=10);
                     translate([XW-2.4,y,z]) rotate([0,90,0]) cylinder(d1=4.2,d2=8.6,h=2.41); }
difference(){
 union(){
  translate([XW-3.5,CY-W/2,-34]) cube([3.5,W,56]);                       // plaque murale
  translate([XW-0.5,CY-20,-5]) cube([CX+DX/2-XW+0.5,40,5]);           // étagère
  for(dy=[-16,16]) hull(){ translate([XW-0.5,CY+dy-2,-34]) cube([0.5,4,28]);
                           translate([CX+DX/2-12,CY+dy-2,-5]) cube([1,4,0.5]); } // goussets
  // rail queue d'aronde
  hull(){ translate([XW-0.5,CY-7.75,-0.01]) cube([CX+DX/2-3-0.6-XW+0.5,15.5,0.01]);
          translate([XW-0.5,CY-10.75,4.7]) cube([CX+DX/2-3-0.6-XW+0.5,21.5,0.01]); }
  intersection(){ translate([CX+DX/2-12,CY,4.05]) sphere(r=1.2); translate([0,0,4.6]) cube([400,400,2]); }
 }
 cs_hole(CY-28,15); cs_hole(CY+28,15); cs_hole(CY,-23);
 // chanfrein avant de l'étagère
 translate([CX+DX/2,CY,0]) rotate([0,45,0]) cube([1.6,44,1.6],center=true);
}
