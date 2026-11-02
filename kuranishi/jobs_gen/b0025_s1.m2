-- b0025: branch 25, codim 4, N 2, live [[-1, -1, 0, 2], [0, 0, 0, 0], [2, 0, -1, -1]], S4-class size 24 (branches [25, 26, 29, 30, 454, 455, 462, 463, 843, 844, 848, 849, 1650, 1651, 1652, 1653, 1754, 1755, 1760, 1761, 1830, 1831, 1835, 1836])
-- W* = N-span of S minus 0 (|.| <= 6): 20 weights; nontrivial 0: False; #c = 3
cvars = {"c_1 r1 x4x4 g[-1, -1, 0, 2]","c_2 r4 x1x4 g[1, -1, -1, 1]","c_3 r6 x1x1 g[2, 0, -1, -1]"};
A0 = QQ[u_1, u_2];
CYCN = 2;
cyc0 = ideal(0_A0);
load "../kur_lib.m2"; load "../kur_gen_lib.m2";
NY = 4*48;
allowedY = {{false,false,true,false,false,true,false,false,true,false,false,false,true,false,false,false,false,false,false,false,false,false,false,true,false,false,true,false,false,true,false,false,true,false,false,false,true,false,false,false,false,false,false,false,false,false,false,true},{false,false,false,true,false,false,false,false,false,true,false,false,false,false,false,false,true,false,false,false,false,false,false,false,false,false,false,true,false,false,false,false,false,true,false,false,false,false,false,false,true,false,false,false,false,false,false,false},{false,false,false,false,false,false,false,true,false,false,true,false,false,false,false,false,false,false,false,false,true,false,false,false,false,false,false,false,false,false,false,true,false,false,true,false,false,false,false,false,false,false,false,false,true,false,false,false},{true,false,false,false,false,false,false,false,false,false,false,true,false,false,false,true,false,false,true,false,false,true,false,false,true,false,false,false,false,false,false,false,false,false,false,true,false,false,false,true,false,false,true,false,false,true,false,false}};
ROWS = {{2,5,12,26,29,36},{3,9,16,27,33,40},{7,10,20,31,34,44},{15,18,21,39,42,45}};
T = QQ[u_1, u_2, c_1, c_2, c_3, y_3, y_6, y_9, y_13, y_24, y_27, y_30, y_33, y_37, y_48, y_52, y_58, y_65, y_76, y_82, y_89, y_104, y_107, y_117, y_128, y_131, y_141, y_145, y_156, y_160, y_163, y_166, y_169, y_180, y_184, y_187, y_190];
cyc = ideal(0_T);
RELS = {{0,(-(((-1))^0*u_2^1)),0,0,1,0,0,0,0,0,0,0,0,0,0,c_1}, {0,0,(-(((-1))^0*u_1^1)),0,0,0,0,0,1,0,0,0,0,0,0,0}, {0,0,0,(-(((-1))^0)),0,0,0,0,0,0,0,0,u_1^1,0,0,0}, {0,0,0,c_2,0,0,(-(((-1))^0)),0,0,u_1^1*u_2^2,0,0,0,0,0,0}, {0,0,0,0,0,0,0,(-(((-1))^0*u_1^1)),0,0,0,0,0,1,0,0}, {c_3,0,0,0,0,0,0,0,0,0,0,(-(((-1))^0*u_2^1)),0,0,1,0}};
UV = {u_1, u_2};
CV = {c_1, c_2, c_3};
CVNAMES = cvars; runGen(1000003, 1);
