-- b0005: branch 5, codim 3, N 1, live [[-1, 0, 0, 1], [0, 0, 0, 0], [1, 0, 0, -1]], S4-class size 6 (branches [5, 6, 9, 14, 15, 17])
-- W* = N-span of S minus 0 (|.| <= 6): 12 weights; nontrivial 0: True; #c = 12
cvars = {"c_1 r1 x2x4 g[-1, 0, 0, 1]","c_2 r1 x1x2 g[0, 0, 0, 0]","c_3 r2 x3x4 g[-1, 0, 0, 1]","c_4 r2 x1x3 g[0, 0, 0, 0]","c_5 r3 x1x1 g[1, 0, 0, -1]","c_6 r3 x4x4 g[-1, 0, 0, 1]","c_7 r3 x1x4 g[0, 0, 0, 0]","c_8 r4 x2x3 g[0, 0, 0, 0]","c_9 r5 x1x2 g[1, 0, 0, -1]","c_10 r5 x2x4 g[0, 0, 0, 0]","c_11 r6 x1x3 g[1, 0, 0, -1]","c_12 r6 x3x4 g[0, 0, 0, 0]"};
A0 = QQ[u_1, u_2, u_3];
CYCN = 1;
cyc0 = ideal(0_A0);
load "../kur_lib.m2"; load "../kur_gen_lib.m2";
NY = 4*48;
allowedY = {{false,false,true,false,false,true,false,false,false,false,false,false,true,false,false,true,false,false,true,false,false,true,false,false,false,false,true,false,false,true,false,false,false,false,false,false,true,false,false,true,false,false,true,false,false,true,false,false},{true,false,false,true,false,false,false,false,false,true,false,false,false,false,false,false,true,false,false,true,false,false,false,false,true,false,false,true,false,false,false,false,false,true,false,false,false,false,false,false,true,false,false,true,false,false,false,false},{false,false,false,false,true,false,false,true,false,false,true,false,false,false,false,false,false,false,false,false,true,false,false,true,false,false,false,false,true,false,false,true,false,false,true,false,false,false,false,false,false,false,false,false,true,false,false,true},{false,false,true,false,false,true,false,false,false,false,false,false,true,false,false,true,false,false,true,false,false,true,false,false,false,false,true,false,false,true,false,false,false,false,false,false,true,false,false,true,false,false,true,false,false,true,false,false}};
ROWS = {{2,5,12,26,29,36},{3,9,16,27,33,40},{7,10,20,31,34,44},{15,18,21,39,42,45}};
T = QQ[u_1, u_2, u_3, c_1, c_2, c_3, c_4, c_5, c_6, c_7, c_8, c_9, c_10, c_11, c_12, y_3, y_6, y_13, y_16, y_19, y_22, y_27, y_30, y_37, y_40, y_43, y_46, y_49, y_52, y_58, y_65, y_68, y_73, y_76, y_82, y_89, y_92, y_101, y_104, y_107, y_117, y_120, y_125, y_128, y_131, y_141, y_144, y_147, y_150, y_157, y_160, y_163, y_166, y_171, y_174, y_181, y_184, y_187, y_190];
cyc = ideal(0_T);
RELS = {{0,(-((1)^0)+c_2),0,0,u_2^1,0,0,c_1,0,0,0,0,0,0,0,0}, {0,0,(-((1)^0)+c_4),0,0,0,0,0,u_3^1,0,0,c_3,0,0,0,0}, {c_5,0,0,(-((1)^0)+c_7),0,0,0,0,0,0,0,0,1,0,0,c_6}, {0,0,0,0,0,0,(-((1)^0*u_1^1)+c_8),0,0,1,0,0,0,0,0,0}, {0,c_9,0,0,0,0,0,(-((1)^0*u_2^1)+c_10),0,0,0,0,0,1,0,0}, {0,0,c_11,0,0,0,0,0,0,0,0,(-((1)^0*u_3^1)+c_12),0,0,1,0}};
UV = {u_1, u_2, u_3};
CV = {c_1, c_2, c_3, c_4, c_5, c_6, c_7, c_8, c_9, c_10, c_11, c_12};
CVNAMES = cvars; runGen(1000037, 2);
