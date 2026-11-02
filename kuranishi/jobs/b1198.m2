-- b1198: branch 1198, codim 4, N 2, live [[-1, 1, -1, 1], [0, 0, 0, 0], [1, 1, -1, -1]], S4-class size 24 (branches [1198, 1199, 1200, 1201, 1208, 1209, 1210, 1211, 1373, 1374, 1381, 1382, 1388, 1389, 1526, 1527, 1532, 1533, 2013, 2014, 2018, 2019, 2066, 2067])
-- W* = N-span of S minus 0 (|.| <= 6): 27 weights; nontrivial 0: False; #c = 2
cvars = {"c_1 r2 x2x4 g[-1, 1, -1, 1]","c_2 r6 x1x2 g[1, 1, -1, -1]"};
A0 = QQ[u_1, u_2];
CYCN = 2;
cyc0 = ideal(0_A0);
load "../kur_lib.m2";
NY = 4*48;
allowedY = {{false,false,true,false,false,true,false,false,false,false,false,false,true,false,false,false,false,true,false,false,false,false,false,false,false,false,true,false,false,true,false,false,false,false,false,false,true,false,false,false,false,true,false,false,false,false,false,false},{false,false,false,true,false,false,false,false,false,true,false,false,false,false,false,false,true,false,false,false,false,false,false,false,false,false,false,true,false,false,false,false,false,true,false,false,false,false,false,false,true,false,false,false,false,false,false,false},{true,false,false,false,false,false,false,true,false,false,true,false,false,false,false,false,false,false,false,true,true,false,false,false,true,false,false,false,false,false,false,true,false,false,true,false,false,false,false,false,false,false,false,true,true,false,false,false},{false,true,false,false,false,false,false,false,false,false,false,false,false,false,false,true,false,false,true,false,false,true,false,false,false,true,false,false,false,false,false,false,false,false,false,false,false,false,false,true,false,false,true,false,false,true,false,false}};
ROWS = {{2,5,12,26,29,36},{3,9,16,27,33,40},{7,10,20,31,34,44},{15,18,21,39,42,45}};
T = QQ[u_1, u_2, c_1, c_2, y_3, y_6, y_13, y_18, y_27, y_30, y_37, y_42, y_52, y_58, y_65, y_76, y_82, y_89, y_97, y_104, y_107, y_116, y_117, y_121, y_128, y_131, y_140, y_141, y_146, y_160, y_163, y_166, y_170, y_184, y_187, y_190];
cyc = ideal(0_T);
RELS = {{0,(-(((-1))^0)),0,0,u_1^1,0,0,0,0,0,0,0,0,0,0,0}, {0,0,(-(((-1))^0*u_2^1)),0,0,0,0,c_1,u_1^2,0,0,0,0,0,0,0}, {0,0,0,(-(((-1))^0*u_1^1)),0,0,0,0,0,0,0,0,u_2^1,0,0,0}, {0,0,0,0,0,0,(-(((-1))^0)),0,0,1,0,0,0,0,0,0}, {0,0,0,0,0,0,0,(-(((-1))^0*u_1^1)),0,0,0,0,0,1,0,0}, {0,c_2,0,0,0,0,0,0,0,0,0,(-(((-1))^0*u_2^1)),0,0,1,0}};
UV = {u_1, u_2};
CV = {c_1, c_2};
runKur();
