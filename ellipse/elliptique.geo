// Gmsh project created on Mon Oct 23 22:32:44 2023
SetFactory("OpenCASCADE");
//+
Ellipse(1) = {-1, 1, 0, 2, 1, 0, 2*Pi};
//+
Circle(2) = {-2, 1, 0, 0.25, 0, 2*Pi};
//+
Circle(3) = {0, 1, 0, 0.5, 0, 2*Pi};
//+
Curve Loop(1) = {1};
//+
Curve Loop(2) = {2};
//+
Curve Loop(3) = {3};
//+
Plane Surface(1) = {1, 2, 3};
//+
Physical Curve("cercle_int1", 10) = {2};
//+
Physical Curve("cercle_int2", 11) = {3};
//+
Physical Curve("ellipse", 20) = {1};
//+
Physical Surface("elliptique", 100) = {1};
