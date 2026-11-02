-- check the D8 parametrisation (b0028_t1_z4_8_12, deg-4 component) against its prime, exactly
Rc = QQ[c_1..c_16];
P = ideal(c_15-1, c_14, c_13-1, c_12, c_8, 5*c_7-7*c_11, c_6-5*c_10, 125*c_5-49*c_9, c_4, 5*c_3+14*c_11, c_2, c_1, c_10*c_16+7*c_10-c_16, c_9*c_16+7*c_9+5*c_11, 7*c_11^2+25*c_16, 5*c_10*c_11-7*c_9-5*c_11, 7*c_9*c_11-125*c_10, 49*c_9^2-625*c_10^2+625*c_10);
F = frac(QQ[s]);
c16 = -7*s^2/25; c10 = c16/(c16+7); c9 = -5*s/(c16+7);
vals = {0, 0, -14*s/5, 0, 49*c9/125, 5*c10, 7*s/5, 0, c9, c10, s, 0, 1, 0, 1, c16};
phi = map(F, Rc, vals);
print("all generators vanish: " | toString all(flatten entries gens P, g -> phi g == 0));
print toString vals;
