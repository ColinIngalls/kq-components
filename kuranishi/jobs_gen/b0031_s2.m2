-- b0031: branch 31, codim 4, N 3, live [[-1, 0, -1, 2], [-1, 0, 2, -1], [0, 0, 0, 0], [2, 0, -1, -1]], S4-class size 12 (branches [31, 32, 33, 449, 450, 451, 837, 838, 839, 1662, 1663, 1664])
-- W* = N-span of S minus 0 (|.| <= 6): 42 weights; nontrivial 0: True; #c = 9
cvars = {"c_1 r1 x1x2 g[0, 0, 0, 0]","c_2 r2 x4x4 g[-1, 0, -1, 2]","c_3 r2 x1x3 g[0, 0, 0, 0]","c_4 r3 x3x3 g[-1, 0, 2, -1]","c_5 r3 x1x4 g[0, 0, 0, 0]","c_6 r4 x2x3 g[0, 0, 0, 0]","c_7 r5 x2x4 g[0, 0, 0, 0]","c_8 r6 x1x1 g[2, 0, -1, -1]","c_9 r6 x3x4 g[0, 0, 0, 0]"};
A0 = QQ[z, u_1, u_2];
CYCN = 3;
cyc0 = ideal(((1)*z^0+(1)*z^1+(1)*z^2)_A0);
load "../kur_lib.m2"; load "../kur_gen_lib.m2";
NY = 4*48;
allowedY = {{false,false,true,false,false,true,false,false,false,false,false,false,true,false,false,false,false,false,false,true,false,false,false,false,false,false,true,false,false,true,false,false,false,false,false,false,true,false,false,false,false,false,false,true,false,false,false,false},{false,false,false,true,false,false,false,false,false,true,false,false,false,false,true,false,true,false,false,false,false,false,false,false,false,false,false,true,false,false,false,false,false,true,false,false,false,false,true,false,true,false,false,false,false,false,false,false},{false,false,false,false,false,false,false,true,false,false,true,false,false,false,false,false,false,false,false,false,true,false,false,false,false,false,false,false,false,false,false,true,false,false,true,false,false,false,false,false,false,false,false,false,true,false,false,false},{true,false,false,false,false,false,false,false,false,false,false,false,false,false,false,true,false,false,true,false,false,true,false,false,true,false,false,false,false,false,false,false,false,false,false,false,false,false,false,true,false,false,true,false,false,true,false,false}};
ROWS = {{2,5,12,26,29,36},{3,9,16,27,33,40},{7,10,20,31,34,44},{15,18,21,39,42,45}};
T = QQ[z, u_1, u_2, c_1, c_2, c_3, c_4, c_5, c_6, c_7, c_8, c_9, y_3, y_6, y_13, y_20, y_27, y_30, y_37, y_44, y_52, y_58, y_63, y_65, y_76, y_82, y_87, y_89, y_104, y_107, y_117, y_128, y_131, y_141, y_145, y_160, y_163, y_166, y_169, y_184, y_187, y_190];
cyc = ideal(((1)*z^0+(1)*z^1+(1)*z^2)_T);
RELS = {{0,(-(z^0)+c_1),0,0,u_1^1,0,0,0,0,0,0,0,0,0,0,0}, {0,0,(-(z^0*u_2^1)+c_3),0,0,0,0,0,1,0,0,0,0,0,0,c_2}, {0,0,0,(-(z^0)+c_5),0,0,0,0,0,0,c_4,0,u_2^1,0,0,0}, {0,0,0,0,0,0,(-(z^0*u_1^1)+c_6),0,0,1,0,0,0,0,0,0}, {0,0,0,0,0,0,0,(-(z^0*u_1^1)+c_7),0,0,0,0,0,1,0,0}, {c_8,0,0,0,0,0,0,0,0,0,0,(-(z^0*u_2^1)+c_9),0,0,1,0}};
UV = {u_1, u_2};
CV = {c_1, c_2, c_3, c_4, c_5, c_6, c_7, c_8, c_9};
CVNAMES = cvars; runGen(1000039, 2);
