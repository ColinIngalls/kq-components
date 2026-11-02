-- degen_F15.m2: parameter-degeneration K_Q screen for F15 (F15  st046_111111_1  stratum 46  e=(1,2,0,0) N=3 P=[[1, 1, -3, 1]]  combo 111111)
load "degen_lib.m2";
LABEL = "F15"; BLOCKS = {};
Kz = toField(QQ[zk]/ideal(zk^2 + zk + 1));
A = QQ[z, p_1, p_2, p_3, p_4, p_5, s1];
FAMRELS = {{(1, 1, 1), (s1*p_3/p_5, 2, 4), ((-z - 1)*s1^2*p_4/p_5, 4, 2)}, {(1, 1, 2), ((-z - 1)*s1*p_4/p_3, 2, 1), (s1^2*p_1/p_3, 4, 4)}, {(1, 1, 3), ((-z - 1)/s1, 3, 1)}, {(1, 1, 4), (z/s1^2*p_2/p_4, 2, 2), (z/s1*p_3/p_4, 4, 1)}, {(1, 2, 3), (z/s1, 3, 2)}, {(1, 3, 4), (s1, 4, 3)}};
runScreen(A, FAMRELS, 6, 4000, 1);
