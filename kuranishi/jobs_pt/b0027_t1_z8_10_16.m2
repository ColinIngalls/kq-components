-- b0027: branch 27, codim 4, N 2, live [[-1, -1, 1, 1], [0, 0, 0, 0], [0, 2, -1, -1], [1, 1, -1, -1], [2, 0, -1, -1]], S4-class size 6 (branches [27, 459, 846, 1191, 1376, 1530])
-- W* = N-span of S minus 0 (|.| <= 6): 70 weights; nontrivial 0: True; #c = 16
cvars = {"c_1 r1 x1x1 g[1, -1, 0, 0]","c_2 r1 x2x2 g[-1, 1, 0, 0]","c_3 r1 x3x4 g[-1, -1, 1, 1]","c_4 r1 x1x2 g[0, 0, 0, 0]","c_5 r2 x2x3 g[-1, 1, 0, 0]","c_6 r2 x1x3 g[0, 0, 0, 0]","c_7 r3 x2x4 g[-1, 1, 0, 0]","c_8 r3 x1x4 g[0, 0, 0, 0]","c_9 r4 x1x3 g[1, -1, 0, 0]","c_10 r4 x2x3 g[0, 0, 0, 0]","c_11 r5 x1x4 g[1, -1, 0, 0]","c_12 r5 x2x4 g[0, 0, 0, 0]","c_13 r6 x1x1 g[2, 0, -1, -1]","c_14 r6 x1x2 g[1, 1, -1, -1]","c_15 r6 x2x2 g[0, 2, -1, -1]","c_16 r6 x3x4 g[0, 0, 0, 0]"};
A0 = QQ[u_1, u_2];
CYCN = 2;
cyc0 = ideal(0_A0);
load "../kur_lib.m2"; load "../kur_pt_lib.m2";
NY = 4*48;
allowedY = {{false,false,true,false,true,true,false,false,false,false,false,false,true,true,false,false,false,false,false,false,false,false,true,false,false,false,true,false,true,true,false,false,false,false,false,false,true,true,false,false,false,false,false,false,false,false,true,false},{false,false,false,true,false,false,false,false,true,true,false,false,false,false,false,false,true,true,false,false,false,false,false,true,false,false,false,true,false,false,false,false,true,true,false,false,false,false,false,false,true,true,false,false,false,false,false,true},{true,true,false,false,false,false,false,true,false,false,true,false,false,false,false,true,false,false,true,false,true,true,false,false,true,true,false,false,false,false,false,true,false,false,true,false,false,false,false,true,false,false,true,false,true,true,false,false},{true,true,false,false,false,false,false,true,false,false,true,false,false,false,false,true,false,false,true,false,true,true,false,false,true,true,false,false,false,false,false,true,false,false,true,false,false,false,false,true,false,false,true,false,true,true,false,false}};
ROWS = {{2,5,12,26,29,36},{3,9,16,27,33,40},{7,10,20,31,34,44},{15,18,21,39,42,45}};
T = QQ[u_1, u_2, c_1, c_2, c_3, c_4, c_5, c_6, c_7, c_8, c_9, c_10, c_11, c_12, c_13, c_14, c_15, c_16, y_3, y_5, y_6, y_13, y_14, y_23, y_27, y_29, y_30, y_37, y_38, y_47, y_52, y_57, y_58, y_65, y_66, y_72, y_76, y_81, y_82, y_89, y_90, y_96, y_97, y_98, y_104, y_107, y_112, y_115, y_117, y_118, y_121, y_122, y_128, y_131, y_136, y_139, y_141, y_142, y_145, y_146, y_152, y_155, y_160, y_163, y_165, y_166, y_169, y_170, y_176, y_179, y_184, y_187, y_189, y_190];
cyc = ideal(0_T);
RELS = {{c_1,(-(((-1))^0)+c_4),0,0,1,c_2,0,0,0,0,0,c_3,0,0,0,0}, {0,0,(-(((-1))^0*u_1^1)+c_6),0,0,0,c_5,0,u_2^1,0,0,0,0,0,0,0}, {0,0,0,(-(((-1))^0*u_2^1)+c_8),0,0,0,c_7,0,0,0,0,u_1^1,0,0,0}, {0,0,c_9,0,0,0,(-(((-1))^0)+c_10),0,0,u_1^1,0,0,0,0,0,0}, {0,0,0,c_11,0,0,0,(-(((-1))^0*u_1^1)+c_12),0,0,0,0,0,1,0,0}, {c_13,c_14,0,0,0,c_15,0,0,0,0,0,(-(((-1))^0*u_2^1)+c_16),0,0,1,0}};
UV = {u_1, u_2};
CV = {c_1, c_2, c_3, c_4, c_5, c_6, c_7, c_8, c_9, c_10, c_11, c_12, c_13, c_14, c_15, c_16};
CVNAMES = cvars; FIX = {13,15}; ZERO = {8,10,16}; runPt(0, 1, {5, 7}, {1, 1});
Tp = ring IDEAL; Rc = QQ[CTV];
Ic = sub(eliminate(YV, IDEAL), Rc);
pr("c-ideal: dim " | toString dim Ic | " degree " | toString degree Ic);
for P in minimalPrimes Ic do (
   pr("--- comp dim " | toString dim P | " deg " | toString degree P);
   pr toString flatten entries mingens P;
   L0 = P + ideal(Rc_"c_3");
   pr("    t1->0 limit: " | toString flatten entries mingens L0 | " dim " | toString dim L0));
