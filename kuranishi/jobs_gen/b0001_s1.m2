-- b0001: branch 1, codim 2, N 1, live [[-1, -1, 0, 2], [0, 0, 0, 0]], S4-class size 12 (branches [1, 3, 4, 7, 11, 12, 13, 16, 18, 22, 23, 24])
-- W* = N-span of S minus 0 (|.| <= 6): 3 weights; nontrivial 0: False; #c = 1
cvars = {"c_1 r1 x4x4 g[-1, -1, 0, 2]"};
A0 = QQ[u_1, u_2, u_3, u_4];
CYCN = 1;
cyc0 = ideal(0_A0);
load "../kur_lib.m2"; load "../kur_gen_lib.m2";
NY = 4*48;
allowedY = {{false,false,true,false,false,true,false,false,false,false,false,false,true,false,false,false,false,false,false,false,false,false,false,true,false,false,true,false,false,true,false,false,false,false,false,false,true,false,false,false,false,false,false,false,false,false,false,true},{false,false,false,true,false,false,false,false,false,true,false,false,false,false,false,false,true,false,false,false,false,false,false,false,false,false,false,true,false,false,false,false,false,true,false,false,false,false,false,false,true,false,false,false,false,false,false,false},{false,false,false,false,false,false,false,true,false,false,true,false,false,false,false,false,false,false,false,false,true,false,false,false,false,false,false,false,false,false,false,true,false,false,true,false,false,false,false,false,false,false,false,false,true,false,false,false},{false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,true,false,false,true,false,false,true,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,false,true,false,false,true,false,false,true,false,false}};
ROWS = {{2,5,12,26,29,36},{3,9,16,27,33,40},{7,10,20,31,34,44},{15,18,21,39,42,45}};
T = QQ[u_1, u_2, u_3, u_4, c_1, y_3, y_6, y_13, y_24, y_27, y_30, y_37, y_48, y_52, y_58, y_65, y_76, y_82, y_89, y_104, y_107, y_117, y_128, y_131, y_141, y_160, y_163, y_166, y_184, y_187, y_190];
cyc = ideal(0_T);
RELS = {{0,(-((1)^0*u_1^1)),0,0,1,0,0,0,0,0,0,0,0,0,0,c_1}, {0,0,(-((1)^0)),0,0,0,0,0,u_2^1*u_4^2,0,0,0,0,0,0,0}, {0,0,0,(-((1)^0)),0,0,0,0,0,0,0,0,u_3^1,0,0,0}, {0,0,0,0,0,0,(-((1)^0*u_2^1)),0,0,1,0,0,0,0,0,0}, {0,0,0,0,0,0,0,(-((1)^0*u_3^1)),0,0,0,0,0,1,0,0}, {0,0,0,0,0,0,0,0,0,0,0,(-((1)^0*u_4^1)),0,0,1,0}};
UV = {u_1, u_2, u_3, u_4};
CV = {c_1};
CVNAMES = cvars; runGen(1000003, 1);
