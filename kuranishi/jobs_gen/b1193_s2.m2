-- b1193: branch 1193, codim 3, N 1, live [[-1, -1, 1, 1], [0, 0, 0, 0], [1, 1, -1, -1]], S4-class size 3 (branches [1193, 1379, 1534])
-- W* = N-span of S minus 0 (|.| <= 6): 12 weights; nontrivial 0: True; #c = 8
cvars = {"c_1 r1 x3x4 g[-1, -1, 1, 1]","c_2 r1 x1x2 g[0, 0, 0, 0]","c_3 r2 x1x3 g[0, 0, 0, 0]","c_4 r3 x1x4 g[0, 0, 0, 0]","c_5 r4 x2x3 g[0, 0, 0, 0]","c_6 r5 x2x4 g[0, 0, 0, 0]","c_7 r6 x1x2 g[1, 1, -1, -1]","c_8 r6 x3x4 g[0, 0, 0, 0]"};
A0 = QQ[u_1, u_2, u_3];
CYCN = 1;
cyc0 = ideal(0_A0);
load "../kur_lib.m2"; load "../kur_gen_lib.m2";
NY = 4*48;
allowedY = {{false,false,true,false,false,true,false,false,false,false,false,false,true,false,false,false,false,false,false,false,false,false,true,false,false,false,true,false,false,true,false,false,false,false,false,false,true,false,false,false,false,false,false,false,false,false,true,false},{false,false,false,true,false,false,false,false,false,true,false,false,false,false,false,false,true,false,false,false,false,false,false,true,false,false,false,true,false,false,false,false,false,true,false,false,false,false,false,false,true,false,false,false,false,false,false,true},{true,false,false,false,false,false,false,true,false,false,true,false,false,false,false,false,false,false,false,false,true,false,false,false,true,false,false,false,false,false,false,true,false,false,true,false,false,false,false,false,false,false,false,false,true,false,false,false},{false,true,false,false,false,false,false,false,false,false,false,false,false,false,false,true,false,false,true,false,false,true,false,false,false,true,false,false,false,false,false,false,false,false,false,false,false,false,false,true,false,false,true,false,false,true,false,false}};
ROWS = {{2,5,12,26,29,36},{3,9,16,27,33,40},{7,10,20,31,34,44},{15,18,21,39,42,45}};
T = QQ[u_1, u_2, u_3, c_1, c_2, c_3, c_4, c_5, c_6, c_7, c_8, y_3, y_6, y_13, y_23, y_27, y_30, y_37, y_47, y_52, y_58, y_65, y_72, y_76, y_82, y_89, y_96, y_97, y_104, y_107, y_117, y_121, y_128, y_131, y_141, y_146, y_160, y_163, y_166, y_170, y_184, y_187, y_190];
cyc = ideal(0_T);
RELS = {{0,(-((1)^0)+c_2),0,0,u_1^1*u_2^1,0,0,0,0,0,0,c_1,0,0,0,0}, {0,0,(-((1)^0)+c_3),0,0,0,0,0,u_1^1*u_3^1,0,0,0,0,0,0,0}, {0,0,0,(-((1)^0*u_3^1)+c_4),0,0,0,0,0,0,0,0,u_2^1,0,0,0}, {0,0,0,0,0,0,(-((1)^0*u_1^1)+c_5),0,0,1,0,0,0,0,0,0}, {0,0,0,0,0,0,0,(-((1)^0*u_2^1)+c_6),0,0,0,0,0,1,0,0}, {0,c_7,0,0,0,0,0,0,0,0,0,(-((1)^0*u_3^1)+c_8),0,0,1,0}};
UV = {u_1, u_2, u_3};
CV = {c_1, c_2, c_3, c_4, c_5, c_6, c_7, c_8};
CVNAMES = cvars; runGen(1000037, 2);
