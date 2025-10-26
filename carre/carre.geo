// Gmsh project created on Mon Oct 23 23:18:26 2023
SetFactory("OpenCASCADE");
//+
Point(1) = {0, 0, 0, 1.0};
//+
Point(2) = {1, 0, 0, 1.0};
//+
Point(3) = {1, 1, 0, 1.0};
//+
Point(4) = {0, 1, 0, 1.0};
//+
Line(1) = {1, 2};
//+
Line(2) = {2, 3};
//+
Line(3) = {3, 4};
//+
Line(4) = {4, 1};
//+
Curve Loop(1) = {4, 1, 2, 3};
//+
Plane Surface(1) = {1};
//+
Physical Curve("ouest", 10) = {4};
//+
Physical Curve("est", 11) = {2};
//+
Physical Curve("Nord", 20) = {3};
//+
Physical Curve("sud", 20) += {1};
//+
Physical Curve("sud", 20) += {1};
//+
Physical Surface("carre", 100) = {1};
