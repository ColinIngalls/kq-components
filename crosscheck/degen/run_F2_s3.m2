-- degen_F2.m2: parameter-degeneration K_Q screen for F2 (F2  st003_111111_2  stratum 3  e=(1,0,0,0) N=2 P=[[0, -1, 1, 0], [1, -2, 0, 1]] )
load "degen_lib.m2";
LABEL = "F2"; BLOCKS = {};
Kz = QQ;
A = QQ[z, p_1, p_2, p_3, s1, s2];

FAMRELS = {{(1, 1, 1), (s2^2*p_1/p_3, 4, 4)}, {(1, 1, 2), (1/s2*p_2/p_1, 2, 1)}, {(1, 1, 3), (-1*p_1/p_2, 3, 1)}, {(1, 2, 3), (s1*p_2^2/p_1^2, 3, 2)}, {(1, 2, 4), (s2*p_1/p_2, 4, 2)}, {(1, 3, 4), (p_2/p_1, 4, 3)}};
runScreen(A, FAMRELS, 5, 6000, 3);
