-- b0038: branch 38, codim 4, N 1, live [[-1, 2, -1, 0], [0, 0, 0, 0], [2, 0, -1, -1]], S4-class size 24 (branches [38, 39, 40, 43, 453, 458, 464, 471, 835, 840, 855, 856, 1654, 1657, 1751, 1762, 1827, 1834, 1890, 1891, 1953, 1960, 2091, 2102])
-- W* = N-span of S minus 0 (|.| <= 6): 16 weights; nontrivial 0: False; #c = 2
cvars = {"c_1 r2 x2x2 g[-1, 2, -1, 0]","c_2 r6 x1x1 g[2, 0, -1, -1]"};
A0 = QQ[u_1, u_2];
CYCN = 1;
cyc0 = ideal(0_A0);
load "../kur_lib.m2";
NY = 4*48;
allowedY = {{false,false,true,false,false,true,false,false,false,false,false,false,true,false,false,false,false,false,false,false,false,false,false,false,false,false,true,false,false,true,false,false,false,false,false,false,true,false,false,false,false,false,false,false,false,false,false,false},{false,false,false,true,false,false,false,false,false,true,false,false,false,false,false,false,true,false,false,false,false,false,false,false,false,false,false,true,false,false,false,false,false,true,false,false,false,false,false,false,true,false,false,false,false,false,false,false},{false,false,false,false,false,false,false,true,false,false,true,false,false,false,false,false,false,true,false,false,true,false,false,false,false,false,false,false,false,false,false,true,false,false,true,false,false,false,false,false,false,true,false,false,true,false,false,false},{true,false,false,false,false,false,false,false,false,false,false,false,false,false,false,true,false,false,true,false,false,true,false,false,true,false,false,false,false,false,false,false,false,false,false,false,false,false,false,true,false,false,true,false,false,true,false,false}};
ROWS = {{2,5,12,26,29,36},{3,9,16,27,33,40},{7,10,20,31,34,44},{15,18,21,39,42,45}};
T = QQ[u_1, u_2, c_1, c_2, y_3, y_6, y_13, y_27, y_30, y_37, y_52, y_58, y_65, y_76, y_82, y_89, y_104, y_107, y_114, y_117, y_128, y_131, y_138, y_141, y_145, y_160, y_163, y_166, y_169, y_184, y_187, y_190];
cyc = ideal(0_T);
RELS = {{0,(-((1)^0*u_1^1)),0,0,1,0,0,0,0,0,0,0,0,0,0,0}, {0,0,(-((1)^0*u_1^6*u_2^1)),0,0,c_1,0,0,1,0,0,0,0,0,0,0}, {0,0,0,(-((1)^0)),0,0,0,0,0,0,0,0,u_1^6*u_2^1,0,0,0}, {0,0,0,0,0,0,(-((1)^0*u_1^1)),0,0,1,0,0,0,0,0,0}, {0,0,0,0,0,0,0,(-((1)^0)),0,0,0,0,0,u_1^3,0,0}, {c_2,0,0,0,0,0,0,0,0,0,0,(-((1)^0*u_2^1)),0,0,1,0}};
UV = {u_1, u_2};
CV = {c_1, c_2};
runKur();
