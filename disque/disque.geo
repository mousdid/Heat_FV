// Gmsh project created on Mon Oct 23 16:14:21 2023
SetFactory("OpenCASCADE");
//+
Circle(1) = {0, 0, 0, 2, 0, 2*Pi};
//+
Curve Loop(1) = {1};
//+
Plane Surface(1) = {1};
//+
Physical Curve("Dirichlet", 10) = {1};
//+
Physical Surface("disque", 100) = {1};
