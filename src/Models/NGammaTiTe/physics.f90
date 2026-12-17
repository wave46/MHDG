!*****************************************
! project: MHDG
! file: physics.f90
! date: 20/09/2017
! Define the physics of the model
!  ******** N-Gamma-Ti-Te system     ****
!*****************************************
MODULE physics
   USE globals
   USE magnetic_field
   IMPLICIT NONE
   ! Minimum electron temperature (normalized) used in the collision frequency of the ion-electron
   ! energy exchange (compute_s, compute_ds_dU); same value as Tmin of the stab = 4 stabilization.
   REAL*8, PARAMETER            :: Te_min_exchange = 1.e-3

CONTAINS

   !*******************************************
   ! Convert physical variable to conservative
   ! variables
   !*******************************************
   SUBROUTINE initPhys()

      ! number of equation of the problem
      phys%Neq = 4
#ifdef NEUTRAL
      phys%Neq = 5
#endif

      ! number of physical variables
      phys%npv = 10
#ifdef NEUTRAL
      phys%npv = 11
#endif

      ALLOCATE (phys%phyVarNam(phys%npv))
      ALLOCATE (phys%conVarNam(phys%Neq))

      phys%phyVarNam = ""
      phys%conVarNam = ""

      ! Set the name of the physical variables
      phys%phyVarNam(1) = "rho" ! density
      phys%phyVarNam(2) = "u"   ! parallel velocity
      phys%phyVarNam(3) = "Ei"  ! total energy of ions
      phys%phyVarNam(4) = "Ee"  ! total energy of electrons
      phys%phyVarNam(5) = "pi"  ! pressure of ions
      phys%phyVarNam(6) = "pe"  ! pressure of electrons
      phys%phyVarNam(7) = "Ti"  ! temperature of ions
      phys%phyVarNam(8) = "Te"  ! temperature of electrons
      phys%phyVarNam(9) = "Csi" ! sound speed
      phys%phyVarNam(10) = "M"   ! Mach
#ifdef NEUTRAL
      phys%phyVarNam(11) = "rhon"   ! density neutral
#endif

      ! Set the name of the conservative variables
      phys%conVarNam(1) = "rho"   ! U1 = rho
      phys%conVarNam(2) = "Gamma" ! U2 = rho*u
      phys%conVarNam(3) = "nEi"   ! U3 = rho*Ei
      phys%conVarNam(4) = "nEe"   ! U4 = rho*Ee
#ifdef NEUTRAL
      phys%conVarNam(5) = "rhon"  ! U5 = rhon
#endif

      simpar%model = 'N-Gamma-Ti-Te'
#ifdef NEUTRAL
      simpar%model = 'N-Gamma-Ti-Te-Neutral'
#endif
      simpar%Ndim = 2
#ifdef TOR3D
      simpar%Ndim = 3
#endif
      simpar%Neq = phys%Neq

      ALLOCATE (simpar%physvar_refval(phys%npv))
      ALLOCATE (simpar%consvar_refval(phys%Neq))
      simpar%physvar_refval = 0.
      simpar%consvar_refval = 0.

      simpar%physvar_refval(1) = simpar%refval_density
      simpar%physvar_refval(2) = simpar%refval_speed
      simpar%physvar_refval(3) = simpar%refval_specenergy
      simpar%physvar_refval(4) = simpar%refval_specenergy
      simpar%physvar_refval(5) = simpar%refval_specpress
      simpar%physvar_refval(6) = simpar%refval_specpress
      simpar%physvar_refval(7) = simpar%refval_temperature
      simpar%physvar_refval(8) = simpar%refval_temperature
      simpar%physvar_refval(9) = simpar%refval_speed
      simpar%physvar_refval(10) = 1.
#ifdef NEUTRAL
      simpar%physvar_refval(11) = simpar%refval_neutral
#endif
      simpar%consvar_refval(1) = simpar%refval_density
      simpar%consvar_refval(2) = simpar%refval_momentum
      simpar%consvar_refval(3) = simpar%refval_specenergydens
      simpar%consvar_refval(4) = simpar%refval_specenergydens
#ifdef NEUTRAL
      simpar%consvar_refval(5) = simpar%refval_neutral
#endif
#ifdef EXPANDEDCX
#ifdef AMJUELCX
      ! coefficients for AMJUEL spline 3.1.8 FJ
      phys%alpha_cx = (/-1.841756e+01, 5.282950e-01, -2.200477e-01, 9.750192e-02, &
         -1.749183e-02, 4.954298e-04, 2.174910e-04, -2.530206e-05, &
         8.230751e-07/)
#endif
#ifdef THERMALCX
      phys%alpha_cx = (/-1.87744894e+01, 4.51800000e-01, -3.58100000e-02, 8.00400000e-03, -6.83700000e-04/)
#endif
#endif
#ifdef AMJUELSPLINES

      ! coefficients for AMJUEL 2.1.5JH
      phys%alpha_iz(:, 1) = (/-3.29264710e+01, 1.42397767e+01, -6.51943873e+00, &
         2.00999615e+00, -4.28959442e-01, 6.04783461e-02, &
         -5.30473797e-03, 2.60694695e-04, -5.46790307e-06/)
      phys%alpha_iz(:, 2) = (/1.29348138e-02, -1.17314396e-02, -7.18982575e-03, &
         1.27597974e-02, -5.34086632e-03, 9.62490059e-04, &
         -7.85487245e-05, 2.31744225e-06, 6.07738004e-09/)
      phys%alpha_iz(:, 3) = (/5.51756251e-03, 1.06344011e-03, 9.24737741e-04, &
         -4.69347962e-03, 2.32458236e-03, -4.18298118e-04, &
         2.73582380e-05, 5.14889078e-08, -4.71289307e-08/)
      phys%alpha_iz(:, 4) = (/-7.85381632e-04, -1.60005353e-03, 2.03702675e-03, &
         -2.38922414e-05, -3.21722808e-04, 7.95723018e-05, &
         -5.91534856e-06, -7.14418252e-09, 1.08685876e-08/)
      phys%alpha_iz(:, 5) = (/1.43612850e-04, 1.13655464e-05, -3.66871720e-04, &
         1.35806992e-04, 6.66058141e-06, -7.44704256e-06, &
         8.66630287e-07, -2.54019475e-08, -3.44841725e-10/)
      phys%alpha_iz(:, 6) = (/-3.88375028e-07, 5.17766228e-05, 5.36863032e-06, &
         -1.45489756e-05, 2.39653187e-06, 1.84915526e-07, &
         -6.11551482e-08, 4.09785784e-09, -8.71418322e-11/)
      phys%alpha_iz(:, 7) = (/-1.48977436e-06, -7.94799990e-06, 3.71395891e-06, &
         4.21203150e-08, -1.78520832e-07, 1.61823364e-08, &
         1.07547317e-09, -2.04865734e-10, 8.02366070e-12/)
      phys%alpha_iz(:, 8) = (/1.41636143e-07, 4.50850568e-07, -3.12576437e-07, &
         5.50604467e-08, 6.09564957e-10, -8.18292830e-10, &
         4.11800067e-11, 3.02791637e-12, -2.39651850e-13/)
      phys%alpha_iz(:, 9) = (/-3.89093208e-09, -8.95261409e-09, 7.45121322e-09, &
         -1.85267764e-09, 1.47020423e-10, 4.83578962e-12, &
         -1.08932309e-12, 1.15585402e-14, 2.17364528e-15/)
      ! coefficients for AMJUEL 2.1.5JH
      phys%alpha_energy_iz(:, 1) = (/-2.50812402e+01, 9.96163441e+00, -4.77618017e+00, &
         1.63071304e+00, -3.86224646e-01, 5.90834812e-02, &
         -5.50214904e-03, 2.82569314e-04, -6.12637364e-06/)
      phys%alpha_energy_iz(:, 2) = (/1.73410814e-02, -1.57330788e-02, 2.97091760e-04, &
         3.45781992e-03, -1.35470702e-03, 2.46767178e-04, &
         -2.55003960e-05, 1.47937419e-06, -3.76891493e-08/)
      phys%alpha_energy_iz(:, 3) = (/-1.89177715e-02, 1.84373426e-02, -3.80775886e-03, &
         -1.18284624e-03, 5.75833588e-04, -9.70777644e-05, &
         9.18691271e-06, -5.35799299e-07, 1.51653965e-08/)
      phys%alpha_energy_iz(:, 4) = (/7.82341508e-03, -7.52650697e-03, 2.10882029e-03, &
         -1.06633298e-05, -6.05390376e-05, 7.78447320e-06, &
         -5.44204893e-07, 4.79775889e-08, -2.40410533e-09/)
      phys%alpha_energy_iz(:, 5) = (/-1.63154981e-03, 1.44548221e-03, -4.15664835e-04, &
         2.94249910e-05, -4.22728571e-07, 7.20587415e-07, &
         -8.99016149e-08, -1.63703056e-09, 3.75320669e-10/)
      phys%alpha_energy_iz(:, 6) = (/1.88643572e-04, -1.43008955e-04, 3.40709882e-05, &
         -8.97623559e-07, -2.35247387e-09, -9.88325233e-08, &
         8.93347501e-09, 5.73579811e-10, -6.00200317e-11/)
      phys%alpha_energy_iz(:, 7) = (/-1.22470024e-05, 7.22137655e-06, -8.30018517e-07, &
         -3.00628338e-07, 4.54414015e-08, 2.57712484e-09, &
         -1.93796015e-10, -6.97804260e-11, 5.01115698e-12/)
      phys%alpha_energy_iz(:, 8) = (/4.17042724e-07, -1.63374822e-07, -2.67173046e-08, &
         2.40019846e-08, -2.85457989e-09, -1.00767541e-10, &
         1.66441312e-11, 1.83602098e-12, -1.64199582e-13/)
      phys%alpha_energy_iz(:, 9) = (/-5.77555689e-09, 1.02821579e-09, 1.14006243e-09, &
         -4.90129725e-10, 3.86861210e-11, 6.21520030e-12, &
         -9.52124215e-13, 1.88492217e-14, 1.25729669e-15/)
      !AMJUEL energy losses
      phys%alpha_energy_rec(:, 1) = (/-2.59245035e+01, -7.29067024e-01, 2.36392587e-02, &
         3.64533393e-03, 1.59418465e-03, -1.21666803e-03, &
         2.37611590e-04, -1.93097764e-05, 5.59925778e-07/)
      phys%alpha_energy_rec(:, 2) = (/1.22209727e-02, -1.54032393e-02, 1.16445335e-02, &
         -1.00582079e-03, -1.58223801e-05, -3.50307014e-04, &
         1.17270978e-04, -1.31840149e-05, 4.97782332e-07/)
      phys%alpha_energy_rec(:, 3) = (/4.27849940e-05, -3.40609378e-03, -5.84520933e-03, &
         6.95635227e-04, 4.07369562e-04, 1.04350030e-04, &
         -6.69518205e-05, 8.84802545e-06, -3.61501382e-07/)
      phys%alpha_energy_rec(:, 4) = (/1.94396774e-03, 1.53224343e-03, 2.85414587e-03, &
         -9.30505637e-04, -9.37916924e-05, 9.53616277e-06, &
         1.18818401e-05, -2.07237071e-06, 9.46698931e-08/)
      phys%alpha_energy_rec(:, 5) = (/-7.12347460e-04, -4.65842377e-04, -5.07748529e-04, &
         2.58489629e-04, 1.49089050e-06, -6.90868188e-06, &
         -4.38151436e-07, 2.05591999e-07, -1.14648523e-08/)
      phys%alpha_energy_rec(:, 6) = (/1.30352340e-04, 5.97244875e-05, 4.21110664e-05, &
         -3.29464390e-05, 2.24529287e-06, 8.23201901e-07, &
         -6.93626717e-08, -7.48963265e-09, 6.77233892e-10/)
      phys%alpha_energy_rec(:, 7) = (/-1.18656075e-05, -4.07084329e-06, -1.25143662e-06, &
         2.11292402e-06, -3.15090101e-07, -2.90533105e-08, &
         6.59224926e-09, -7.07379703e-11, -1.77649634e-11/)
      phys%alpha_energy_rec(:, 8) = (/5.33445563e-07, 1.37870988e-07, -1.62655575e-08, &
         -6.54468284e-08, 1.63196564e-08, -3.16903852e-10, &
         -1.77888796e-10, 1.04708751e-11, 7.19919506e-14/)
      phys%alpha_energy_rec(:, 9) = (/-9.34985789e-09, -1.81807973e-09, 1.07345881e-09, &
         7.81029308e-10, -2.98409303e-10, 2.44276577e-11, &
         1.16076211e-12, -1.87744627e-13, 3.92930028e-15/)
      ! coefficients for AMJUEL 2.1.8JH
#ifdef THREEBODYREC
      phys%alpha_rec(:, 1) = (/-2.85572848e+01, -7.66404261e-01, -4.93042400e-03, &
         -5.38683098e-03, -1.62603924e-04, 6.08090765e-06, &
         2.10110205e-05, -2.77071760e-06, 1.03823594e-07/)
      phys%alpha_rec(:, 2) = (/3.48856323e-02, -3.58323337e-03, -3.62024535e-03, &
         -9.53284048e-04, 1.88804863e-04, -1.01489068e-05, &
         2.24567656e-05, -4.69598237e-06, 2.52316661e-07/)
      phys%alpha_rec(:, 3) = (/-2.79964439e-02, -7.45251429e-03, 6.95871196e-03, &
         4.63175381e-04, 1.28857769e-04, -1.14502889e-04, &
         -2.24562427e-06, 3.25087887e-06, -2.14539040e-07/)
      phys%alpha_rec(:, 4) = (/1.20954532e-02, 2.70929976e-03, -2.13925730e-03, &
         -5.37117970e-04, -1.63458052e-05, 5.94219398e-05, &
         -2.94487376e-06, -9.38729079e-07, 7.38143524e-08/)
      phys%alpha_rec(:, 5) = (/-2.43663080e-03, -7.74512977e-04, 4.60388371e-04, &
         1.54335050e-04, -9.60103695e-06, -1.21185172e-05, &
         1.00210510e-06, 1.39239163e-07, -1.29971368e-08/)
      phys%alpha_rec(:, 6) = (/2.83789372e-04, 1.14244470e-04, -5.99163684e-05, &
         -2.25756584e-05, 3.42526239e-06, 1.11896550e-06, &
         -1.29132080e-07, -1.13909329e-08, 1.26518958e-09/)
      phys%alpha_rec(:, 7) = (/-1.88651117e-05, -9.38278352e-06, 4.72926255e-06, &
         1.73078295e-06, -4.07701994e-07, -4.27532157e-08, &
         7.78615546e-09, 5.17850560e-10, -6.85420397e-11/)
      phys%alpha_rec(:, 8) = (/6.75215560e-07, 3.90280010e-07, -1.99348540e-07, &
         -6.61824078e-08, 2.04204110e-08, 3.70861611e-10, &
         -2.44112778e-10, -9.45240216e-12, 1.83661503e-12/)
      phys%alpha_rec(:, 9) = (/-1.00589386e-08, -6.38741159e-09, 3.35258987e-09, &
         1.01336428e-09, -3.70797772e-10, 7.06845011e-12, &
         3.77320848e-12, -4.67272402e-14, -1.64049236e-14/)
      ! coefficients for AMJUEL 2.1.8a
#else
      phys%alpha_rec(:, 1) = (/-2.86177956e+01, -7.25199707e-01, -1.73502332e-02, &
         -3.55775280e-03, -2.77788226e-04, 2.06029540e-05, &
         1.59323839e-05, -2.11658076e-06, 7.66599010e-08/)
      phys%alpha_rec(:, 2) = (/-1.78616692e-02, 3.21096605e-03, -3.11251743e-03, &
         1.55896611e-03, -9.32993286e-05, -1.28371165e-04, &
         3.70550340e-05, -3.85417246e-06, 1.40078912e-07/)
      phys%alpha_rec(:, 3) = (/6.39155334e-04, 4.55025150e-03, 1.07786335e-03, &
         -1.03733153e-03, 1.09633177e-04, 7.31231189e-05, &
         -2.40723586e-05, 2.66239203e-06, -1.00895147e-07/)
      phys%alpha_rec(:, 4) = (/-4.50941526e-04, -1.88230646e-03, -2.61695897e-04, &
         2.81723717e-04, -4.56748839e-05, -1.06480515e-05, &
         4.91521392e-06, -6.12084620e-07, 2.49521491e-08/)
      phys%alpha_rec(:, 5) = (/7.09545902e-05, 3.98313304e-04, 5.45933281e-05, &
         -4.40781517e-05, 8.49578724e-06, -1.49877643e-07, &
         -3.34660940e-07, 5.66372822e-08, -2.67848413e-09/)
      phys%alpha_rec(:, 6) = (/-5.66030993e-06, -4.85183529e-05, -8.63530868e-06, &
         4.64601735e-06, -7.26107627e-07, 1.19908760e-07, &
         -4.91275369e-09, -1.47422116e-09, 1.17013833e-10/)
      phys%alpha_rec(:, 7) = (/1.16018663e-07, 3.40483450e-06, 8.38310637e-07, &
         -3.36565455e-07, 2.32699294e-08, -5.66807913e-09, &
         1.30239368e-09, -7.37309518e-11, -1.58825470e-13/)
      phys%alpha_rec(:, 8) = (/7.56498607e-09, -1.28083999e-07, -4.13335200e-08, &
         1.42835079e-08, 2.20808955e-10, -1.01855404e-10, &
         -3.16901361e-11, 4.31445723e-12, -1.22634522e-13/)
      phys%alpha_rec(:, 9) = (/-2.96981503e-10, 1.98283997e-09, 7.87249173e-10, &
         -2.52215335e-10, -1.98997939e-11, 7.76657896e-12, &
         -1.78376276e-13, -4.79167750e-14, 2.32940245e-15/)
#endif
#endif
#ifdef NEUTRAL
      ! allocate atomic data
      phys%E = (/0, 1, 10, 20, 30, 40, 50, 60, 70, 80, 90, 100, 200, 250, 270, 300, 350, 400, 500, 600, 700, 1000/)
      phys%theta = (/0, 5, 10, 15, 20, 25, 30, 35, 40, 45, 50, 55, 60, 65, 70, 75, 80, 85, 90/)

      phys%RN_DW(1, :) = (/0.7987, 0.8017, 0.8047, 0.8078, 0.8169, 0.8260, 0.8351, 0.8482, 0.8612, 0.8743, 0.8928, &
         0.9114, 0.9261, 0.9409, 0.9514, 0.9620, 0.9682, 0.9716, 0.9751/)
      phys%RN_DW(2, :) = (/0.7949, 0.7980, 0.8010, 0.8040, 0.8131, 0.8223, 0.8314, 0.8446, 0.8578, 0.8710, 0.8898, &
         0.9085, 0.9238, 0.9391, 0.9504, 0.9618, 0.9687, 0.9725, 0.9763/)
      phys%RN_DW(3, :) = (/0.7614, 0.7643, 0.7672, 0.7702, 0.7793, 0.7885, 0.7977, 0.8125, 0.8272, 0.8420, 0.8622, &
         0.8824, 0.9029, 0.9234, 0.9417, 0.9601, 0.9730, 0.9800, 0.9871/)
      phys%RN_DW(4, :) = (/0.7242, 0.7270, 0.7297, 0.7325, 0.7418, 0.7511, 0.7604, 0.7768, 0.7933, 0.8097, 0.8316, &
         0.8534, 0.8797, 0.9059, 0.9321, 0.9582, 0.9778, 0.9885, 0.9991/)
      phys%RN_DW(5, :) = (/0.7091, 0.7119, 0.7146, 0.7174, 0.7265, 0.7357, 0.7448, 0.7607, 0.7766, 0.7925, 0.8148, &
         0.8371, 0.8645, 0.8919, 0.9220, 0.9520, 0.9765, 0.9900, 1.0000/)
      phys%RN_DW(6, :) = (/0.6941, 0.6968, 0.6995, 0.7023, 0.7113, 0.7203, 0.7293, 0.7446, 0.7599, 0.7753, 0.7981, &
         0.8208, 0.8494, 0.8780, 0.9118, 0.9457, 0.9752, 0.9916, 1.0000/)
      phys%RN_DW(7, :) = (/0.6790, 0.6817, 0.6844, 0.6872, 0.6960, 0.7049, 0.7138, 0.7285, 0.7433, 0.7580, 0.7813, &
         0.8045, 0.8343, 0.8640, 0.9017, 0.9395, 0.9738, 0.9932, 1.0000/)
      phys%RN_DW(8, :) = (/0.6730, 0.6755, 0.6781, 0.6806, 0.6894, 0.6983, 0.7072, 0.7220, 0.7369, 0.7518, 0.7740, &
         0.7962, 0.8260, 0.8558, 0.8945, 0.9333, 0.9711, 0.9932, 1.0000/)
      phys%RN_DW(9, :) = (/0.6671, 0.6694, 0.6717, 0.6740, 0.6828, 0.6917, 0.7005, 0.7156, 0.7306, 0.7456, 0.7667, &
         0.7879, 0.8178, 0.8476, 0.8874, 0.9271, 0.9683, 0.9933, 1.0000/)
      phys%RN_DW(10, :) = (/0.6611, 0.6632, 0.6653, 0.6674, 0.6762, 0.6851, 0.6939, 0.7091, 0.7242, 0.7394, 0.7595, &
         0.7795, 0.8095, 0.8395, 0.8802, 0.9209, 0.9655, 0.9933, 1.0000/)
      phys%RN_DW(11, :) = (/0.6552, 0.6570, 0.6589, 0.6608, 0.6696, 0.6785, 0.6873, 0.7026, 0.7179, 0.7332, 0.7522, &
         0.7712, 0.8013, 0.8313, 0.8730, 0.9147, 0.9627, 0.9933, 1.0000/)
      phys%RN_DW(12, :) = (/0.6492, 0.6509, 0.6525, 0.6542, 0.6630, 0.6719, 0.6807, 0.6961, 0.7115, 0.7269, 0.7449, &
         0.7629, 0.7930, 0.8232, 0.8659, 0.9085, 0.9599, 0.9934, 1.0000/)
      phys%RN_DW(13, :) = (/0.6117, 0.6157, 0.6197, 0.6237, 0.6300, 0.6364, 0.6427, 0.6584, 0.6741, 0.6898, 0.7107, &
         0.7315, 0.7588, 0.7861, 0.8273, 0.8685, 0.9315, 0.9904, 1.0000/)
      phys%RN_DW(14, :) = (/0.6024, 0.6053, 0.6081, 0.6110, 0.6196, 0.6282, 0.6368, 0.6513, 0.6658, 0.6804, 0.7006, &
         0.7209, 0.7475, 0.7740, 0.8144, 0.8547, 0.9199, 0.9882, 1.0000/)
      phys%RN_DW(15, :) = (/0.5981, 0.6010, 0.6039, 0.6069, 0.6156, 0.6243, 0.6330, 0.6476, 0.6622, 0.6768, 0.6969, &
         0.7170, 0.7436, 0.7702, 0.8102, 0.8502, 0.9153, 0.9872, 1.0000/)
      phys%RN_DW(16, :) = (/0.5924, 0.5954, 0.5985, 0.6015, 0.6102, 0.6189, 0.6276, 0.6423, 0.6569, 0.6715, 0.6917, &
         0.7120, 0.7382, 0.7644, 0.8041, 0.8438, 0.9091, 0.9857, 1.0000/)
      phys%RN_DW(17, :) = (/0.5839, 0.5869, 0.5900, 0.5930, 0.6019, 0.6108, 0.6196, 0.6344, 0.6492, 0.6640, 0.6840, &
         0.7041, 0.7303, 0.7565, 0.7954, 0.8344, 0.8997, 0.9829, 1.0000/)
      phys%RN_DW(18, :) = (/0.5767, 0.5794, 0.5821, 0.5848, 0.5939, 0.6031, 0.6122, 0.6273, 0.6423, 0.6574, 0.6774, &
         0.6974, 0.7235, 0.7497, 0.7882, 0.8267, 0.8908, 0.9799, 1.0000/)
      phys%RN_DW(19, :) = (/0.5639, 0.5669, 0.5698, 0.5728, 0.5819, 0.5911, 0.6002, 0.6150, 0.6298, 0.6445, 0.6653, &
         0.6860, 0.7119, 0.7378, 0.7758, 0.8137, 0.8766, 0.9739, 1.0000/)
      phys%RN_DW(20, :) = (/0.5528, 0.5555, 0.5582, 0.5609, 0.5700, 0.5791, 0.5881, 0.6039, 0.6197, 0.6355, 0.6566, &
         0.6777, 0.7032, 0.7288, 0.7658, 0.8028, 0.8649, 0.9671, 1.0000/)
      phys%RN_DW(21, :) = (/0.5425, 0.5451, 0.5477, 0.5503, 0.5599, 0.5694, 0.5790, 0.5943, 0.6097, 0.6250, 0.6466, &
         0.6683, 0.6952, 0.7222, 0.7581, 0.7941, 0.8554, 0.9609, 1.0000/)
      phys%RN_DW(22, :) = (/0.5174, 0.5210, 0.5247, 0.5283, 0.5379, 0.5474, 0.5570, 0.5730, 0.5890, 0.6050, 0.6253, &
         0.6456, 0.6741, 0.7026, 0.7381, 0.7737, 0.8327, 0.9419, 1.0000/)
#endif
   END SUBROUTINE initPhys

   !*******************************************
   ! Convert physical variable to conservative
   ! variables
   !*******************************************
   PURE SUBROUTINE phys2cons(up, ua)
      REAL*8, DIMENSION(:, :), INTENT(IN)  :: up
      REAL*8, DIMENSION(:, :), INTENT(OUT) :: ua

      ua(:, 1) = ABS(up(:, 1))
      ua(:, 2) = up(:, 1)*up(:, 2)
      ua(:, 3) = up(:, 1)*up(:, 3)
      ua(:, 4) = up(:, 1)*up(:, 4)
#ifdef NEUTRAL
      ua(:, 5) = ABS(up(:, 11))
#endif

   END SUBROUTINE phys2cons

   !*******************************************
   ! Convert conservative variable to physical
   ! variables
   !*******************************************
   PURE SUBROUTINE cons2phys(ua, up)
      REAL*8, DIMENSION(:, :), INTENT(IN)  :: ua
      REAL*8, DIMENSION(:, :), INTENT(OUT) :: up
      REAL*8, DIMENSION(SIZE(ua, 1))       :: U1

      U1 = MAX(ua(:, 1), 1e-20)

      up(:, 1) = ABS(U1)                                                           ! density
      up(:, 2) = ua(:, 2)/U1                                            ! u parallel
      up(:, 3) = ua(:, 3)/U1                                            ! total energy of ions
      up(:, 4) = ua(:, 4)/U1                                            ! total energy of electrons
      up(:, 5) = (2./(3.*phys%Mref)*(ua(:, 3) - 0.5*ua(:, 2)**2/U1)) ! pressure of ions
      up(:, 6) = (2./(3.*phys%Mref)*ua(:, 4))                              ! pressure of electrons
      up(:, 7) = MAX(up(:, 5)/U1, 1e-20)                                           ! temperature of ions
      up(:, 8) = MAX(up(:, 6)/U1, 1e-20)                                         ! temperature of electrons
      up(:, 9) = SQRT(MAX((up(:, 5) + up(:, 6))/U1*phys%Mref, 1e-20))                        ! sound speed
      up(:, 10) = up(:, 2)/up(:, 9)                                           ! Mach
#ifdef NEUTRAL
      up(:, 11) = ABS(ua(:, 5))                                                 ! density neutral
#endif

   END SUBROUTINE cons2phys

   ! ******************************
   ! Split diffusion terms
   ! ******************************
   PURE SUBROUTINE compute_W2(U, W2, diff_n, diff_u)
      REAL*8, INTENT(IN)        :: U(:)
      REAL*8, INTENT(IN)        :: diff_n, diff_u
      REAL*8, INTENT(OUT)       :: W2(:)
      W2 = 0.
      W2(1) = (diff_n - diff_u)*U(2)/U(1)
   END SUBROUTINE compute_W2

   SUBROUTINE compute_W3(U, W3, diff_n, diff_u, diff_e)
      REAL*8, INTENT(IN)        :: U(:)
      REAL*8, INTENT(IN)        :: diff_n, diff_u, diff_e
      REAL*8                    :: W3(:)
      REAL*8                    :: rhovar
      REAL*8                    :: sigmavar

      rhovar = (diff_e - diff_u)
      sigmavar = (diff_n - diff_e)

      W3 = 0.
      W3(1) = sigmavar*U(3)/U(1) + rhovar*(U(2)/U(1))**2
      W3(2) = -rhovar*U(2)/U(1)
   END SUBROUTINE compute_W3

   SUBROUTINE compute_W4(U, W4, diff_n, diff_ee)
      REAL*8, INTENT(IN)        :: U(:)
      REAL*8, INTENT(IN)        :: diff_n, diff_ee
      REAL*8                    :: W4(:)

      W4 = 0.
      W4(1) = (diff_n - diff_ee)*U(4)/U(1)
   END SUBROUTINE compute_W4

   PURE SUBROUTINE compute_dW2_dU(U, dW2_dU, diff_n, diff_u)
      REAL*8, INTENT(IN)        :: U(:)
      REAL*8, INTENT(IN)        :: diff_n, diff_u
      REAL*8, INTENT(OUT)       :: dW2_dU(:, :)
      dW2_dU = 0.
      dW2_dU(1, 1) = -U(2)/(U(1)**2)
      dW2_dU(1, 2) = 1./U(1)

      dW2_dU = (diff_n - diff_u)*dW2_dU
   END SUBROUTINE compute_dW2_dU

   SUBROUTINE compute_dW3_dU(U, res, diff_n, diff_u, diff_e)
      REAL*8, INTENT(IN)        :: U(:)
      REAL*8, INTENT(IN)        :: diff_n, diff_u, diff_e
      REAL*8                    :: res(:, :)
      REAL*8                    :: rhovar
      REAL*8                    :: sigmavar

      rhovar = (diff_e - diff_u)
      sigmavar = (diff_n - diff_e)

      res = 0.
      res(1, 1) = -sigmavar*U(3)/(U(1)**2) - 2*rhovar*(U(2)**2)/(U(1)**3)
      res(1, 2) = 2*rhovar*U(2)/(U(1)**2)
      res(1, 3) = sigmavar*1./U(1)

      res(2, 1) = rhovar*U(2)/(U(1)**2)
      res(2, 2) = -rhovar*1./U(1)
   END SUBROUTINE compute_dW3_dU

   SUBROUTINE compute_dW4_dU(U, res, diff_n, diff_ee)
      REAL*8, INTENT(IN)        :: U(:)
      REAL*8, INTENT(IN)        :: diff_n, diff_ee
      REAL*8                    :: res(:, :)
      res = 0.
      res(1, 1) = -U(4)*(diff_n - diff_ee)/(U(1)**2)
      res(1, 4) = 1.*(diff_n - diff_ee)/U(1)
   END SUBROUTINE compute_dW4_dU

   !*****************************************
   ! Jacobian matrices
   !****************************************
   SUBROUTINE jacobianMatrices(U, A)
      REAL*8, INTENT(IN)        :: U(:)
      REAL*8, INTENT(OUT)       :: A(:, :)
      ![ 0,                                           1,                              0,                0; ...
      ! -2/3*U(2)**2/U(1)**2                          4/3*U(2)/U(1)                   2/3,              2/3; ...
      ! -5/3*U(2)*U(3)/U(1)**2+2/3*U(2)**3/U(1)**3    5/3*U(3)/U(1)-U(2)**2/U(1)**2   5/3*U(2)/U(1),    0 ;   ...
      ! -5/3*U(4)*U(2)/U(1)**2,                       5/3*U(4)/U(1),                  0,                5/3*U(2)/U(1)]
      ! k equation line
      ! -U(6)*U(2)/U(1)**2,                           U(6)/U(1),                      0,                0,            0,        U(2)/U(1)]
      A = 0.d0
      IF (switch%decoup) THEN
         A(1, 2) = 1.

         A(2, 1) = (-U(2)**2/U(1)**2 + phys%Mref)
         A(2, 2) = 2.*U(2)/U(1)

         A(3, 1) = -5./3.*U(2)*U(3)/U(1)**2 + 2./3.*U(2)**3/U(1)**3
         A(3, 2) = 5./3.*U(3)/U(1) - U(2)**2/U(1)**2
         A(3, 3) = 5./3.*U(2)/U(1)

         A(4, 1) = -5./3.*U(4)*U(2)/U(1)**2
         A(4, 2) = 5./3.*U(4)/U(1)
         A(4, 4) = 5./3.*U(2)/U(1)
      ELSE

         A(1, 2) = 1.

         A(2, 1) = -2./3.*U(2)**2/U(1)**2
         A(2, 2) = 4./3.*U(2)/U(1)
         A(2, 3) = 2./3.
         A(2, 4) = 2./3.

         A(3, 1) = -5./3.*U(2)*U(3)/U(1)**2 + 2./3.*U(2)**3/U(1)**3
         A(3, 2) = 5./3.*U(3)/U(1) - U(2)**2/U(1)**2
         A(3, 3) = 5./3.*U(2)/U(1)

         A(4, 1) = -5./3.*U(4)*U(2)/U(1)**2
         A(4, 2) = 5./3.*U(4)/U(1)
         A(4, 4) = 5./3.*U(2)/U(1)

#ifdef NEUTRAL
#ifdef NEUTRALCONVECTION
         A(5, 1) = -U(5)*U(2)/U(1)**2
         A(5, 2) = U(5)/U(1)
         A(5, 5) = U(2)/U(1)
         !A(5, :) = simpar%refval_time/(simpar%refval_length**2*phys%diff_n)*A(5,:)
#endif
#endif
      END IF
   END SUBROUTINE jacobianMatrices

   !*****************************************
   ! Jacobian matrix for face computations
   !****************************************
   SUBROUTINE jacobianMatricesFace(U, bn, An)
      REAL*8, INTENT(IN)        :: U(:), bn
      REAL*8, INTENT(OUT)       :: An(:, :)
      An = 0.d0
      IF (switch%decoup) THEN
         An(1, 2) = 1.

         An(2, 1) = (-U(2)**2/U(1)**2 + phys%Mref)
         An(2, 2) = 2.*U(2)/U(1)

         An(3, 1) = -5./3.*U(2)*U(3)/U(1)**2 + 2./3.*U(2)**3/U(1)**3
         An(3, 2) = 5./3.*U(3)/U(1) - U(2)**2/U(1)**2
         An(3, 3) = 5./3.*U(2)/U(1)

         An(4, 1) = -5./3.*U(4)*U(2)/U(1)**2
         An(4, 2) = 5./3.*U(4)/U(1)
         An(4, 4) = 5./3.*U(2)/U(1)
      ELSE
         An(1, 2) = 1.

         An(2, 1) = -2./3.*U(2)**2/U(1)**2
         An(2, 2) = 4./3.*U(2)/U(1)
         An(2, 3) = 2./3.
         An(2, 4) = 2./3.

         An(3, 1) = -5./3.*U(2)*U(3)/U(1)**2 + 2./3.*U(2)**3/U(1)**3
         An(3, 2) = 5./3.*U(3)/U(1) - U(2)**2/U(1)**2
         An(3, 3) = 5./3.*U(2)/U(1)

         An(4, 1) = -5./3.*U(4)*U(2)/U(1)**2
         An(4, 2) = 5./3.*U(4)/U(1)
         An(4, 4) = 5./3.*U(2)/U(1)
#ifdef NEUTRAL
#ifdef NEUTRALCONVECTION
         An(5, 1) = -U(5)*U(2)/U(1)**2
         An(5, 2) = U(5)/U(1)
         An(5, 5) = U(2)/U(1)
         !An(5, :) = simpar%refval_time/(simpar%refval_length**2*phys%diff_n)*An(5,:)
#endif
#endif
      END IF
      An = bn*An
   END SUBROUTINE jacobianMatricesFace

   !*****************************************
   ! Jacobian matrix for the Bohm BC
   !****************************************
   SUBROUTINE jacobianMatricesBohm(U, A)
      REAL*8, INTENT(IN)        :: U(:)
      REAL*8, INTENT(OUT)       :: A(:, :)
      REAL*8                    :: auxi, auxe

      A = 0.
      auxi = (5.-2.*phys%Gmbohm)/3.
      auxe = (5.-2.*phys%Gmbohme)/3.
      A(1, 1) = auxi*(U(2)**3/U(1)**3 - U(2)*U(3)/U(1)**2)
      A(1, 2) = auxi*(U(3)/U(1) - 3./2.*U(2)**2/U(1)**2)
      A(1, 3) = auxi*U(2)/U(1)

      A(2, 1) = -auxe*U(2)*U(4)/U(1)**2
      A(2, 2) = auxe*U(4)/U(1)
      A(2, 4) = auxe*U(2)/U(1)

#ifdef NEUTRAL
#ifdef NEUTRALCONVECTION
      A(5, 1) = -U(5)*U(2)/U(1)**2
      A(5, 2) = U(5)/U(1)
      A(5, 5) = U(2)/U(1)
      !A(5, :) = simpar%refval_time/(simpar%refval_length**2*phys%diff_n)*A(5,:)
#endif
#endif

   END SUBROUTINE jacobianMatricesBohm

#ifdef NEUTRAL
   !*****************************************
   ! Jacobian matrices for Neutrals
   !****************************************
   SUBROUTINE jacobianMatricesN(U, Up, Q, b, sigmaviz, sigmavcx, Ax, Ay)
      REAL*8, INTENT(IN)        :: U(:), Up(:), Q(:, :), b(:), sigmaviz, sigmavcx
      REAL*8, INTENT(OUT)       :: Ax(:, :), Ay(:, :)
      REAL*8                    :: GradTi(simpar%Ndim), GradTimod, Vnn, Csnn

      GradTi(1) = 2./(3*phys%Mref)*((U(2)**2/U(1)**3 - U(3)/U(1)**2)*Q(1, 1) - (U(2)/U(1)**2)*Q(1, 2) + 1./U(1)*Q(1, 3))
      GradTi(2) = 2./(3*phys%Mref)*((U(2)**2/U(1)**3 - U(3)/U(1)**2)*Q(2, 1) - (U(2)/U(1)**2)*Q(2, 2) + 1./U(1)*Q(2, 3))
      GradTi = simpar%refval_temperature/simpar%refval_length*GradTi

      GradTimod = SQRT(GradTi(1)**2 + GradTi(2)**2)

      Vnn = simpar%refval_charge/(simpar%refval_mass*simpar%refval_density)*GradTimod/(U(1)*(ABS(sigmaviz) + ABS(sigmavcx)))
      Csnn = SQRT(simpar%refval_charge*simpar%refval_temperature/simpar%refval_mass*Up(7))

      Ax = 0.d0
      !Neutral convective velocity
      !  if (Csnn .ge. Vnn) then
      !     Ax(5,5) = simpar%refval_charge/(simpar%refval_mass*simpar%refval_density)*GradTi(1)/(U(1)*(abs(sigmaviz) + abs(sigmavcx)))
      !  else
      !     Ax(5,5) = simpar%refval_charge/(simpar%refval_mass*simpar%refval_density)*GradTi(1)/(U(1)*(abs(sigmaviz) + abs(sigmavcx)))*Csnn/Vnn
      !  endif
      !  Ax = Ax/simpar%refval_speed
      !Neutral velocity parallel to magnetic field
      Ax(5, 5) = Ax(5, 5) - Up(2)*b(1)

      Ay = 0.d0
      !  if (Csnn .ge. Vnn) then
      !     Ay(5,5) = simpar%refval_charge/(simpar%refval_mass*simpar%refval_density)*GradTi(2)/(U(1)*(abs(sigmaviz) + abs(sigmavcx)))
      !  else
      !     Ay(5,5) = simpar%refval_charge/(simpar%refval_mass*simpar%refval_density)*GradTi(2)/(U(1)*(abs(sigmaviz) + abs(sigmavcx)))*Csnn/Vnn
      !  endif
      !  Ay = Ay/simpar%refval_speed
      !Neutral velocity parallel to magnetic field
      Ay(5, 5) = Ay(5, 5) - Up(2)*b(2)

      Ax = 0.
      Ay = 0.

   END SUBROUTINE jacobianMatricesN
#endif

   !*****************************************
   ! Set the perpendicular diffusion
   !****************************************

   SUBROUTINE setLocalDiff(xy, u, d_iso, d_ani)

      REAL*8, INTENT(IN)                  :: xy(:, :)
      REAL*8, INTENT(IN)                  :: u(:, :)
      REAL*8, INTENT(OUT)                 :: d_iso(:, :, :), d_ani(:, :, :)
      REAL*8                              :: iperdiff(SIZE(d_iso, 3))
#ifdef NEUTRAL
      INTEGER                             :: i
      REAL*8                                            :: ti_min = 1e-6, ti
      REAL*8, DIMENSION(SIZE(u, 1))        :: U1, U2, U3, U4, U5, sigmaviz, sigmavnn, sigmavcx, Dnn
#endif

      ! d_iso(Neq,Neq,Ngauss),d_ani(Neq,Neq,Ngauss)
      ! first index corresponds to the equation
      ! second index corresponds to the unknown
      ! third index correspond to the gauss point
      ! example d_iso(2,3,ig) is the diffusion in the non-diagonal
      ! diffusion term in the second equation/third variable
      ! d_iso>0,d_ani=0 is an isotropic diffusion
      ! d_iso>0,d_ani=d_iso is a perpendicular diffusion
      ! d_iso=0,d_ani<0 is a (positive) parallel diffusion

      d_iso = 0.
      d_ani = 0.
      !*****************************
      ! Diagonal terms
      !*****************************
      d_iso(1, 1, :) = phys%diff_n
      d_iso(2, 2, :) = phys%diff_u
      d_iso(3, 3, :) = phys%diff_e
      d_iso(4, 4, :) = phys%diff_ee
      IF ((switch%ME .EQV. .TRUE.) .AND. (switch%testcase .GT. 84)) THEN
         IF (switch%testcase .EQ. 85) THEN !Iter core-edge with evolving equilibria plus diffusion decrease
            d_iso(1, 1, :) = phys%diff_n - (phys%diff_n - 0.5*simpar%refval_time/simpar%refval_length**2)/14.65*(phys%I_p - 0.35)
            d_iso(2, 2, :) = phys%diff_u - (phys%diff_u - 0.5*simpar%refval_time/simpar%refval_length**2)/14.65*(phys%I_p - 0.35)
            d_iso(3, 3, :) = phys%diff_e - (phys%diff_e - 0.5*simpar%refval_time/simpar%refval_length**2)/14.65*(phys%I_p - 0.35)
            d_iso(4, 4, :) = phys%diff_ee - (phys%diff_ee - 0.5*simpar%refval_time/simpar%refval_length**2)/14.65*(phys%I_p - 0.35)
         ELSE IF (switch%testcase .EQ. 86) THEN
            d_iso(1, 1, :) = MAX(switch%diffmin, phys%diff_n - 2.18*simpar%refval_time/simpar%refval_length**2*(TANH((phys%I_p - 0.35)/5.)))
            d_iso(2, 2, :) = MAX(switch%diffmin, phys%diff_u - 2.18*simpar%refval_time/simpar%refval_length**2*(TANH((phys%I_p - 0.35)/5.)))
            d_iso(3, 3, :) = MAX(switch%diffmin, phys%diff_e - 2.18*simpar%refval_time/simpar%refval_length**2*(TANH((phys%I_p - 0.35)/5.)))
            d_iso(4, 4, :) = MAX(switch%diffmin, phys%diff_ee - 2.18*simpar%refval_time/simpar%refval_length**2*(TANH((phys%I_p - 0.35)/5.)))
         ELSE IF (switch%testcase .EQ. 87) THEN
            d_iso(1, 1, :) = phys%diff_n - 0.5*simpar%refval_time/simpar%refval_length**2*(TANH((phys%I_p - 0.35)/5.))
            d_iso(2, 2, :) = phys%diff_u - 0.5*simpar%refval_time/simpar%refval_length**2*(TANH((phys%I_p - 0.35)/5.))
            d_iso(3, 3, :) = phys%diff_e - 0.5*simpar%refval_time/simpar%refval_length**2*(TANH((phys%I_p - 0.35)/5.))
            d_iso(4, 4, :) = phys%diff_ee - 0.5*simpar%refval_time/simpar%refval_length**2*(TANH((phys%I_p - 0.35)/5.))
         END IF
         phys%ME_diff_n = d_iso(1, 1, 1)
         phys%ME_diff_u = d_iso(2, 2, 1)
         phys%ME_diff_e = d_iso(3, 3, 1)
         phys%ME_diff_ee = d_iso(4, 4, 1)
      END IF

#ifdef NEUTRAL
      !d_iso(5, 5, :) = phys%diff_nn
      U1 = u(:, 1)
      U2 = u(:, 2)
      U3 = u(:, 3)
      U4 = u(:, 4)
      U5 = u(:, 5)

#ifndef CONSTANTNEUTRALDIFF
      DO i = 1, SIZE(u, 1)
         CALL compute_sigmaviz(u(i, :), sigmaviz(i))
         CALL compute_sigmavnn(u(i, :), sigmavnn(i))
         CALL compute_sigmavcx(u(i, :), sigmavcx(i))
      END DO
      !ti = max(simpar%refval_temperature*2./(3.*phys%Mref)*(U3/U1 - 1./2.*(U2/U1)**2),0.1)
      !Dnn = simpar%refval_charge*ti/(simpar%refval_mass*simpar%refval_density*U1*(sigmaviz + sigmavcx))
      !Dnn = Dnn*simpar%refval_time/simpar%refval_length**2

      !Set a threshold on Dnn
      DO i = 1, SIZE(Dnn, 1)
#ifndef DNNSMOOTH
         ti = MAX(simpar%refval_temperature*2./(3.*phys%Mref)*(U3(i)/U1(i) - 1./2.*(U2(i)/U1(i))**2), ti_min)
         Dnn(i) = simpar%refval_charge*ti/(simpar%refval_mass*simpar%refval_density*(U1(i)*(sigmaviz(i) + sigmavcx(i)) + U5(i)*sigmavnn(i)))
         Dnn(i) = Dnn(i)*simpar%refval_time/simpar%refval_length**2
         IF (Dnn(i) .GT. phys%diff_nn) THEN
            d_iso(5, 5, i) = phys%diff_nn
         ELSEIF (Dnn(i) < 10.*d_iso(1, 1, i)) THEN
            d_iso(5, 5, i) = 10.*d_iso(1, 1, i)
         ELSE
            d_iso(5, 5, i) = Dnn(i)
         END IF
#else
         ! DNNSMOOTH
         ti = simpar%refval_temperature*2./(3.*phys%Mref)*(U3(i)/U1(i) - 1./2.*(U2(i)/U1(i))**2)
         CALL softplus(ti, ti_min)
         Dnn(i) = simpar%refval_charge*ti/(simpar%refval_mass*simpar%refval_density*(U1(i)*(sigmaviz(i) + sigmavcx(i)) + U5(i)*sigmavnn(i)))
         Dnn(i) = Dnn(i)*simpar%refval_time/simpar%refval_length**2

         CALL double_softplus(Dnn(i), 10.*phys%diff_n, phys%diff_nn)
         d_iso(5, 5, i) = Dnn(i)
#endif
         ! DNNSMOOTH
      END DO
#else
      d_iso(5, 5, :) = phys%diff_nn
      ! CONSTANTNEUTRALDIFF
#endif
      ! CONSTANTNEUTRALDIFF
#endif
      ! NEUTRALS

      d_ani(1, 1, :) = d_iso(1, 1, :)
      d_ani(2, 2, :) = d_iso(2, 2, :)
      d_ani(3, 3, :) = d_iso(3, 3, :)
      d_ani(4, 4, :) = d_iso(4, 4, :)
      IF ((switch%ME .EQV. .TRUE.) .AND. (switch%testcase .GT. 84)) THEN !Iter core-edge with evolving equilibria plus diffusion decrease
         IF (switch%testcase .EQ. 85) THEN
            d_ani(1, 1, :) = phys%diff_n - (phys%diff_n - 0.5*simpar%refval_time/simpar%refval_length**2)/14.65*(phys%I_p - 0.35)
            d_ani(2, 2, :) = phys%diff_u - (phys%diff_u - 0.5*simpar%refval_time/simpar%refval_length**2)/14.65*(phys%I_p - 0.35)
            d_ani(3, 3, :) = phys%diff_e - (phys%diff_e - 0.5*simpar%refval_time/simpar%refval_length**2)/14.65*(phys%I_p - 0.35)
            d_ani(4, 4, :) = phys%diff_ee - (phys%diff_ee - 0.5*simpar%refval_time/simpar%refval_length**2)/14.65*(phys%I_p - 0.35)
         ELSE IF (switch%testcase .EQ. 86) THEN
            d_ani(1, 1, :) = MAX(switch%diffmin, phys%diff_n - 2.18*simpar%refval_time/simpar%refval_length**2*(TANH((phys%I_p - 0.35)/5.)))
            d_ani(2, 2, :) = MAX(switch%diffmin, phys%diff_u - 2.18*simpar%refval_time/simpar%refval_length**2*(TANH((phys%I_p - 0.35)/5.)))
            d_ani(3, 3, :) = MAX(switch%diffmin, phys%diff_e - 2.18*simpar%refval_time/simpar%refval_length**2*(TANH((phys%I_p - 0.35)/5.)))
            d_ani(4, 4, :) = MAX(switch%diffmin, phys%diff_ee - 2.18*simpar%refval_time/simpar%refval_length**2*(TANH((phys%I_p - 0.35)/5.)))
         ELSE IF (switch%testcase .EQ. 87) THEN
            d_ani(1, 1, :) = phys%diff_n - 0.5*simpar%refval_time/simpar%refval_length**2*(TANH((phys%I_p - 0.35)/5.))
            d_ani(2, 2, :) = phys%diff_u - 0.5*simpar%refval_time/simpar%refval_length**2*(TANH((phys%I_p - 0.35)/5.))
            d_ani(3, 3, :) = phys%diff_e - 0.5*simpar%refval_time/simpar%refval_length**2*(TANH((phys%I_p - 0.35)/5.))
            d_ani(4, 4, :) = phys%diff_ee - 0.5*simpar%refval_time/simpar%refval_length**2*(TANH((phys%I_p - 0.35)/5.))
         END IF
      END IF

#ifdef NEUTRAL
      d_ani(5, 5, :) = 0.
#endif

      !*****************************
      ! Non diagonal terms
      !*****************************
      ! No non-diagonal terms defined for this model
      CALL computeIperDiffusion(xy, u, iperdiff)
      d_iso(1, 1, :) = d_iso(1, 1, :) + iperdiff
      d_iso(2, 2, :) = d_iso(2, 2, :) + iperdiff
      d_iso(3, 3, :) = d_iso(3, 3, :) + iperdiff
      d_iso(4, 4, :) = d_iso(4, 4, :) + iperdiff

   END SUBROUTINE setLocalDiff

   !*******************************************
   ! Compute local diffusion in points
   !*******************************************
   SUBROUTINE computeIperDiffusion(X, u, ipdiff)
      REAL*8, INTENT(IN)        :: X(:, :), u(:, :)
      REAL*8, INTENT(OUT)       :: ipdiff(:)
      REAL*8                    :: d, dref, maxamp
      REAL*8, ALLOCATABLE       :: xcorn(:), ycorn(:)
      REAL*8                    :: rad(SIZE(X, 1))
      REAL*8                    :: h, rhog
      INTEGER                   :: i, g, opt

      ipdiff = 0.

      IF (switch%difcor .GT. 0) THEN

         SELECT CASE (switch%difcor)
          CASE (1)
            ! Circular case with infinitely small limiter
            ALLOCATE (xcorn(1), ycorn(1))
            xcorn = geom%R0
            ycorn = -0.75
          CASE (2)
            ! Circular case with infinitely small limiter
            ALLOCATE (xcorn(1), ycorn(1))
            xcorn = geom%R0
            ycorn = -0.287
          CASE (3)
            ! West
            ALLOCATE (xcorn(1), ycorn(1))
            xcorn = 2.7977
            ycorn = -0.5128
          CASE (4)
            ! ITER
            ALLOCATE (xcorn(4), ycorn(4))
            xcorn(1) = 4.023150000000000
            ycorn(1) = -2.544840000000000
            xcorn(2) = 6.23648
            ycorn(2) = -3.23689
            xcorn(3) = 4.02837
            ycorn(3) = 3.588
            xcorn(4) = 5.74627
            ycorn(4) = 4.51401
          CASE DEFAULT
            WRITE (6, *) "case not valid"
            STOP
         END SELECT

         !!**********************************************************
         !! Gaussian around the corner
         !!**********************************************************
         h = 1e-1
         DO i = 1, SIZE(xcorn)
            rad = SQRT((X(:, 1)*phys%lscale - xcorn(i))**2 + (X(:, 2)*phys%lscale - ycorn(i))**2)
            ipdiff = ipdiff + numer%dc_coe*EXP(-(2*rad/h)**2)

         END DO
         DO i = 1, SIZE(ipdiff)
            IF (ipdiff(i) < 1e-5) ipdiff(i) = 0.
         END DO
         DEALLOCATE (xcorn, ycorn)
      END IF

      maxamp = 4.
      opt = 2
      IF (switch%limrho .EQ. 2 .AND. MINVAL(u(:, 1)) .LT. numer%minrho) THEN
         DO g = 1, SIZE(u, 1)
            rhog = u(g, 1)
            IF (rhog < 0.) rhog = 0.
            IF (rhog < numer%minrho) THEN
               d = numer%minrho - rhog ! 0 < d < minrho
               IF (opt .EQ. 1) THEN
                  dref = maxamp*d/numer%minrho  ! 0 < dref < maxamp
                  !                                    ipdiff(g) = exp(dref) ! 1 < ipdiff(g) < exp(maxamp)
                  ipdiff(g) = ipdiff(g) + EXP(dref) - 1 ! 0 < ipdiff(g) < exp(maxamp)-1
               ELSE IF (opt == 2) THEN
                  ipdiff(g) = ipdiff(g) + 1./((1.-d/numer%minrho)*2 + 1./50.) - 1.
               END IF
            END IF
         END DO
      END IF
   END SUBROUTINE computeIperDiffusion

   !*****************************************
   ! Pinch term
   !***************************************
   PURE SUBROUTINE computePinch(b, psi, APinch)
      REAL*8, INTENT(IN)        :: b(:), psi
      REAL*8, INTENT(OUT)       :: APinch(:, :)
      REAL*8                    :: v_p, bnorm(2)

      APinch = 0.

      bnorm = b(:)/NORM2(b)
      v_p = phys%v_p*(psi**2 + psi**2*TANH((0.95 - psi)/0.02))
      !if (v_p .lt. 1.e-4/simpar%refval_speed) v_p = 0.

      APinch(1, 1) = v_p*bnorm(2)
      APinch(1, 2) = v_p*(-bnorm(1))
   END SUBROUTINE computePinch

   !*****************************************
   ! Curvature term matrix
   !****************************************
   SUBROUTINE GimpMatrix(U, divb, G)
      REAL*8, INTENT(IN)        :: U(:), divb
      REAL*8, INTENT(OUT)       :: G(:, :)

      !G = divb*[              0,                            0,                            0                              0; ...
      !                  1/3*U(2)**2/U(1)**2            -2/3*U(2)/U(1)                      2/3,                           2/3;...
      !                        0                             0                             0                              0; ...
      !                        0                             0                             0                              0];

      G = 0.d0
      IF (switch%decoup) THEN
         G(2, 1) = phys%Mref
      ELSE
         G(2, 1) = 1./3.*U(2)**2/U(1)**2
         G(2, 2) = -2./3.*U(2)/U(1)
         G(2, 3) = 2./3.
         G(2, 4) = 2./3.
      END IF
      G = divb*G
   END SUBROUTINE GimpMatrix

   !*****************************************
   ! Parallel diffusion terms
   !****************************************
   SUBROUTINE computeVi(U, V)
      REAL*8, INTENT(IN)        :: U(:)
      REAL*8, INTENT(OUT)       :: V(:)
      V = 0.d0
      V(1) = U(2)**2/U(1)**3 - U(3)/U(1)**2
      V(2) = -U(2)/U(1)**2
      V(3) = 1./U(1)
   END SUBROUTINE computeVi

   SUBROUTINE computeVe(U, V)
      REAL*8, INTENT(IN)        :: U(:)
      REAL*8, INTENT(OUT)       :: V(:)
      V = 0.d0
      V(1) = -U(4)/U(1)**2
      V(4) = 1./U(1)
   END SUBROUTINE computeVe

   SUBROUTINE compute_dV_dUi(U, dV_dU)
      REAL*8, INTENT(IN)        :: U(:)
      REAL*8, INTENT(OUT)       :: dV_dU(:, :)
      dV_dU = 0.
      dV_dU(1, 1) = 2*U(3)/U(1)**3 - 3*U(2)**2/U(1)**4
      dV_dU(1, 2) = 2*U(2)/U(1)**3
      dV_dU(1, 3) = -1/U(1)**2
      dV_dU(2, 1) = 2*U(2)/U(1)**3
      dV_dU(2, 2) = -1/U(1)**2
      dV_dU(3, 1) = -1/U(1)**2
   END SUBROUTINE compute_dV_dUi

   SUBROUTINE compute_dV_dUe(U, dV_dU)
      REAL*8, INTENT(IN)        :: U(:)
      REAL*8, INTENT(OUT)       :: dV_dU(:, :)
      dV_dU = 0.
      dV_dU(1, 1) = 2*U(4)/U(1)**3
      dV_dU(1, 4) = -1/U(1)**2
      dV_dU(4, 1) = -1/U(1)**2
   END SUBROUTINE compute_dV_dUe

   FUNCTION computeAlphai(U) RESULT(res)
      REAL*8                    :: U(:)
      REAL*8                    :: res, aux
      REAL*8, PARAMETER         :: tol = 1.e-20
      aux = U(3)/U(1) - 0.5*U(2)**2/U(1)**2
      IF ((2./(3.*phys%Mref)*aux > 1.) .AND. (switch%testcase .NE. 2)) THEN
         res = (3.*phys%Mref/2)**(phys%epn)
      ELSE
         IF (aux < tol) aux = tol
         res = aux**phys%epn
      END IF
   END FUNCTION computeAlphai

   FUNCTION computeAlphae(U) RESULT(res)
      REAL*8                    :: U(:)
      REAL*8                    :: res, aux
      REAL*8, PARAMETER         :: tol = 1.e-20
      aux = U(4)/U(1)
      IF ((2./(3.*phys%Mref)*aux > 1.) .AND. (switch%testcase .NE. 2)) THEN
         res = (3.*phys%Mref/2)**(phys%epn)
      ELSE
         IF (aux < tol) aux = tol
         res = aux**phys%epn
      END IF
   END FUNCTION computeAlphae

   SUBROUTINE compute_dAlpha_dUi(U, res)
      REAL*8, INTENT(IN)        :: U(:)
      REAL*8, INTENT(OUT)       :: res(:)
      REAL*8                    :: aux
      REAL*8, PARAMETER         :: tol = 1.e-20

      aux = U(3)/U(1) - 0.5*U(2)**2/U(1)**2

      IF ((2./(3.*phys%Mref)*aux > 1.) .AND. (switch%testcase .NE. 2)) THEN !! don't apply flux limiter if it is a convergence test
         res = 0.
      ELSE
         IF (aux < 0) aux = tol
         res = 0.d0
         res(1) = -U(3)/U(1)**2 + U(2)**2/U(1)**3
         res(2) = -U(2)/U(1)**2
         res(3) = 1./U(1)
         res = phys%epn*aux**(phys%epn - 1)*res
      END IF
   END SUBROUTINE compute_dAlpha_dUi

   SUBROUTINE compute_dAlpha_dUe(U, res)
      REAL*8, INTENT(IN)        :: U(:)
      REAL*8, INTENT(OUT)       :: res(:)
      REAL*8                    :: aux
      REAL*8, PARAMETER         :: tol = 1.e-20

      aux = U(4)/U(1)

      IF ((2./(3.*phys%Mref)*aux > 1.) .AND. (switch%testcase .NE. 2)) THEN !! don't apply flux limiter if it is a convergence test
         res = 0.
      ELSE
         IF (aux < 0) aux = tol
         res = 0.d0
         res(1) = -U(4)/U(1)**2
         res(4) = 1./U(1)
         res = phys%epn*aux**(phys%epn - 1)*res
      END IF
   END SUBROUTINE compute_dAlpha_dUe

   ! ******************************
   ! Parallel electric field terms
   ! ******************************
   SUBROUTINE compute_W(U, W)
      REAL*8, INTENT(IN)        :: U(:)
      REAL*8                    :: W

      W = 2./3.*U(2)/U(1)
   END SUBROUTINE compute_W

   SUBROUTINE compute_dW_dU(U, res)
      REAL*8, INTENT(IN)        :: U(:)
      REAL*8                    :: res(:, :)
      res = 0.
      res(4, 1) = -2./3.*U(2)/U(1)**2
      res(4, 2) = 2./3./U(1)
   END SUBROUTINE compute_dW_dU

   ! ******************************
   ! Temperature exchange terms
   ! ******************************
   ! s = C U1^2.5/D^1.5 W,   W = U4 - U3 + U2^2/(2 U1)  (prop. to n (Te - Ti)),   D = U4 (= 3 Mref/2 n Te)
   ! The collision frequency (1/Te^1.5) is evaluated with Te >= Te_min_exchange, i.e.
   ! D = MAX(U4, 3 Mref/2 Te_min_exchange U1); W is not clipped. Below the floor s is linear in (Te - Ti)
   ! with a frozen collision frequency: continuous across the floor and with a bounded Jacobian.
   ! (Previously U4 < 1e-20 was clipped to 1e-20: (U1/U4)^2.5 ~ 1e50 in the Jacobian made the local
   ! element matrix numerically singular as soon as the electron energy went negative at a node.)
   SUBROUTINE compute_s(U, s)
      REAL*8, INTENT(IN)        :: U(:)
      REAL*8                    :: s, U1, D, W
      REAL*8, PARAMETER         :: tol = 1.e-20
      U1 = MAX(U(1), tol)
      D = MAX(U(4), 1.5*phys%Mref*Te_min_exchange*U1)
      W = U(4) - U(3) + 0.5*(U(2)**2/U1)
      ! keeping this thing for high diffusion, but take care for low values
      IF ((phys%diff_ee .GT. 0.0380) .AND. (switch%testcase .NE. 2)) THEN
         s = 1./(phys%tie*0.0380/phys%diff_ee)*(2./3./phys%Mref)**(-0.5)*(U1**(2.5)/D**1.5)*W
      ELSE
         s = 1./(phys%tie)*(2./3./phys%Mref)**(-0.5)*(U1**(2.5)/D**1.5)*W
      END IF

      !s = 1./phys%tie*(2./3./phys%Mref)**(-0.5)*(U1**(2.5)/U4**1.5)*(U4 - U3 + 0.5*(U(2)**2/U1))
   END SUBROUTINE compute_s

   SUBROUTINE compute_ds_dU(U, res)
      REAL*8, INTENT(IN)        :: U(:)
      REAL*8                    :: res(:), U1, U4, U3, Dmin, f
      REAL*8, PARAMETER         :: tol = 1.e-20

      U1 = MAX(U(1), tol)
      U4 = U(4)
      U3 = U(3)
      Dmin = 1.5*phys%Mref*Te_min_exchange*U1

      res = 0.
      IF (U4 .GE. Dmin) THEN
         res(1) = 2.5*(U1/U4)**1.5*(U4 - U3 + 0.5*(U(2)**2/U1)) - 0.5*U1**0.5*U(2)**2/U4**1.5
         res(2) = U(2)*(U1/U4)**1.5
         res(3) = -U1**2.5/U4**1.5
         res(4) = -1.5*(U1/U4)**2.5*(U4 - U3 + 0.5*U(2)**2/U1) + U1**2.5/U4**1.5
      ELSE
         ! floor active: s/C = U1^2.5/Dmin^1.5 W = f U1 W, f = (3 Mref/2 Te_min_exchange)^-1.5
         ! (d(U1 W)/dU1 = W - U2^2/(2 U1) = U4 - U3)
         f = (1.5*phys%Mref*Te_min_exchange)**(-1.5)
         res(1) = f*(U4 - U3)
         res(2) = f*U(2)
         res(3) = -f*U1
         res(4) = f*U1
      END IF

      ! keeping this thing for high diffusion, but take care for low values
      IF ((phys%diff_ee .GT. 0.0380) .AND. (switch%testcase .NE. 2)) THEN
         res = 1./(phys%tie*0.0380/phys%diff_ee)*(2./3./phys%Mref)**(-0.5)*res
      ELSE
         res = 1./(phys%tie)*(2./3./phys%Mref)**(-0.5)*res
      END IF
      !res = 1./phys%tie*(2./3./phys%Mref)**(-0.5)*res

   END SUBROUTINE compute_ds_dU

   !*****************************
   !Ohmic Heating Source
   !*****************************
   SUBROUTINE compute_Sohmic(U, Sohmic)
      REAL*8, INTENT(IN)        :: U(:)
      REAL*8                    :: Sohmic, U1, U4
      REAL*8, PARAMETER         :: tol = 1.e-20
      U1 = U(1)
      U4 = U(4)
      IF (U4 < tol) U4 = tol
      IF (U1 < tol) U1 = tol
      Sohmic = phys%Zeff*phys%Pohmic*(((3*phys%Mref)/2)**1.5)*((U1/U4)**1.5)
   END SUBROUTINE compute_Sohmic

   SUBROUTINE compute_dSohmic_dU(U, res)
      REAL*8, INTENT(IN)        :: U(:)
      REAL*8                    :: res(:), U1, U4
      REAL*8, PARAMETER         :: tol = 1.e-20
      U1 = U(1)
      U4 = U(4)
      IF (U4 < tol) U4 = tol
      IF (U1 < tol) U1 = tol
      res = 0.
      res(1) = (1.5*U1**0.5)/(U4**1.5)
      res(4) = -(1.5*U1**1.5)/(U4**2.5)
      res = phys%Zeff*phys%Pohmic*(((3*phys%Mref)/2)**1.5)*res
   END SUBROUTINE compute_dSohmic_dU

   ! ******************************
   ! Neutral Source terms
   ! ******************************
#ifdef NEUTRAL
   SUBROUTINE compute_RN(E, theta, RN)
      ! Compute the recycling coefficeint RN(E,theta) interpolating the TRIM data
      USE interpolation
      REAL*8, INTENT(IN)        :: E, theta
      REAL*8, INTENT(OUT)       :: RN
      REAL*8                    :: E_clipped, theta_clipped
      INTEGER                   :: ip, jp

      RN = 1.

      ip = SIZE(phys%E)
      jp = SIZE(phys%theta)

      E_clipped = MAX(1.e-20, MIN(1.e3 - 1.e-20, E))
      theta_clipped = MAX(1.e-20, MIN(90.-1.e-20, theta))

      RN = interpolate(ip, phys%E, jp, phys%theta, phys%RN_DW, E_clipped, theta_clipped, 1.e-12)

   END SUBROUTINE compute_RN

   SUBROUTINE compute_niz(U, niz)
      REAL*8, INTENT(IN)        :: U(:)
      REAL*8                    :: niz, U1, U5
      REAL*8, PARAMETER         :: tol = 1.e-20
      U1 = U(1)
      U5 = U(5)
      IF (U1 < tol) U1 = tol
      IF (U5 < tol) U5 = tol
      niz = U1*U5
   END SUBROUTINE compute_niz

   SUBROUTINE compute_dniz_dU(U, res)
      REAL*8, INTENT(IN)        :: U(:)
      REAL*8                    :: res(:), U1, U5
      REAL*8, PARAMETER         :: tol = 1.e-20
      U1 = U(1)
      U5 = U(5)
      IF (U1 < tol) U1 = tol
      IF (U5 < tol) U5 = tol
      res = 0.
      res(1) = U5
      res(5) = U1
   END SUBROUTINE compute_dniz_dU

   SUBROUTINE compute_nrec(U, nrec)
      REAL*8, INTENT(IN)        :: U(:)
      REAL*8                    :: nrec, U1
      REAL*8, PARAMETER         :: tol = 1.e-20
      U1 = U(1)
      IF (U1 < tol) U1 = tol
      nrec = U1**2
   END SUBROUTINE compute_nrec

   SUBROUTINE compute_dnrec_dU(U, res)
      REAL*8, INTENT(IN)        :: U(:)
      REAL*8                    :: res(:), U1
      REAL*8, PARAMETER         :: tol = 1.e-20
      U1 = U(1)
      IF (U1 < tol) U1 = tol
      res = 0.
      res(1) = 2.*U1
   END SUBROUTINE compute_dnrec_dU

   SUBROUTINE compute_fGammacx(U, fGammacx)
      REAL*8, INTENT(IN)        :: U(:)
      REAL*8                    :: fGammacx, U2, U5
      REAL*8, PARAMETER         :: tol = 1.e-20
      U2 = U(2)
      U5 = U(5)
      IF (U5 < tol) U5 = tol
      fGammacx = U2*U5
   END SUBROUTINE compute_fGammacx

   SUBROUTINE compute_dfGammacx_dU(U, res)
      REAL*8, INTENT(IN)        :: U(:)
      REAL*8                    :: res(:), U2, U5
      REAL*8, PARAMETER         :: tol = 1.e-20
      U2 = U(2)
      U5 = U(5)
      IF (U5 < tol) U5 = tol
      res = 0.
      res(2) = U5
      res(5) = U2
   END SUBROUTINE compute_dfGammacx_dU

   SUBROUTINE compute_fGammarec(U, fGammarec)
      REAL*8, INTENT(IN)        :: U(:)
      REAL*8                    :: fGammarec, U1, U2
      REAL*8, PARAMETER         :: tol = 1.e-20
      U1 = U(1)
      U2 = U(2)
      IF (U1 < tol) U1 = tol
      fGammarec = U1*U2
   END SUBROUTINE compute_fGammarec

   SUBROUTINE compute_dfGammarec_dU(U, res)
      REAL*8, INTENT(IN)        :: U(:)
      REAL*8                    :: res(:), U1, U2
      REAL*8, PARAMETER         :: tol = 1.e-20
      U1 = U(1)
      U2 = U(2)
      IF (U1 < tol) U1 = tol
      res = 0.
      res(1) = U2
      res(2) = U1
   END SUBROUTINE compute_dfGammarec_dU

#ifdef TEMPERATURE
#ifndef AMJUELSPLINES
   SUBROUTINE compute_sigmaviz(U, sigmaviz)
      REAL*8, INTENT(IN)        :: U(:)
      REAL*8                    :: sigmaviz, U1, U4, T0, Ery, E0
      REAL*8, PARAMETER         :: tol = 1.e-20
      U1 = U(1)
      U4 = U(4)
      T0 = 50.
      Ery = 13.6
      IF (U1 < tol) U1 = tol
      IF (U4 < tol) U4 = tol
      E0 = (2.*T0*U4)/(3.*phys%Mref*Ery*U1)
      !Threshold on Te >= 0.2 eV
      IF (E0*Ery .LE. 0.05) E0 = 0.05/Ery
      sigmaviz = 1.e-11*SQRT(E0)*(1./((Ery**1.5)*(6.+E0)))*EXP(-1./E0)
   END SUBROUTINE compute_sigmaviz

   SUBROUTINE compute_dsigmaviz_dU(U, res)
      REAL*8, INTENT(IN)        :: U(:)
      REAL*8                    :: res(:), U1, U4, T0, Ery, E0
      REAL*8, PARAMETER         :: tol = 1.e-20
      U1 = U(1)
      U4 = U(4)
      T0 = 50.
      Ery = 13.6
      IF (U1 < tol) U1 = tol
      IF (U4 < tol) U4 = tol
      res = 0.
      E0 = (2.*T0*U4)/(3.*phys%Mref*Ery*U1)
      !Threshold on Te >= 0.2 eV
      !if (E0*Ery .le. 0.05)  E0 = 0.05/Ery
      IF (E0*Ery .GE. 0.05) THEN
         res(1) = (1./U1)*(-1./2 + 1./((6./E0) + 1) - 1./E0)
         res(4) = 1./(2.*U4) - 1./(6.*(U4/E0) + U4) + 1./(E0*U4)
         res = 1.e-11*SQRT(E0)*(1./((Ery**1.5)*(6.+E0)))*EXP(-1./E0)*res
      END IF
   END SUBROUTINE compute_dsigmaviz_dU

   SUBROUTINE compute_sigmavrec(U, sigmavrec)
      REAL*8, INTENT(IN)        :: U(:)
      REAL*8                    :: sigmavrec, U1, U4, T0, Ery, E0
      REAL*8, PARAMETER         :: tol = 1.e-20
      U1 = U(1)
      U4 = U(4)
      T0 = 50.
      Ery = 13.6
      IF (U1 < tol) U1 = tol
      IF (U4 < tol) U4 = tol
      E0 = (Ery*3.*phys%Mref*U1)/(T0*2.*U4)
      !Threshold on Te >= 0.1 eV
      IF (E0/Ery .GE. 10.) E0 = 10.*Ery
      sigmavrec = 5.2e-20*SQRT(E0)*(0.43 + 0.5*LOG(E0) + 0.469*(E0**(-1./3)))
   END SUBROUTINE compute_sigmavrec

   SUBROUTINE compute_dsigmavrec_dU(U, res)
      REAL*8, INTENT(IN)        :: U(:)
      REAL*8                    :: res(:), U1, U4, T0, Ery, E0
      REAL*8, PARAMETER         :: tol = 1.e-20
      U1 = U(1)
      U4 = U(4)
      T0 = 50.
      Ery = 13.6
      IF (U1 < tol) U1 = tol
      IF (U4 < tol) U4 = tol
      E0 = (Ery*3.*phys%Mref*U1)/(T0*2.*U4)
      res = 0.
      !Threshold on Te >= 0.1 eV
      IF (E0/Ery .LE. 10.) THEN
         res(1) = 5.2e-20*SQRT(E0)*(0.43 + 0.5*LOG(E0) + 0.469*(E0**(-1./3)))/(2.*U1) + 5.2e-20*SQRT(E0)*(0.5/U1 +&
         &0.469*(E0**(-1./3))*(-1./(3.*U1)))
         res(4) = -5.2e-20*SQRT(E0)*(0.43 + 0.5*LOG(E0) + 0.469*(E0**(-1./3)))/(2.*U4) + 5.2e-20*SQRT(E0)*(-0.5/U4 +&
         &0.469*(E0**(-1./3))*(1./(3.*U4)))
      END IF
   END SUBROUTINE compute_dsigmavrec_dU
#else

   ! Routines for 2D splines in te, ne loglogspace
   SUBROUTINE compute_2D_eirene_rate(te, ne, alpha, rate)
      ! this routine calculates eirene rate in te, ne space
      ! if in the region of applicability, then just takes the values according to the splines
      ! if ne>ne_max (LTE limit) or ne<ne_min (Corona limit) then no more dependancy on ne
      ! if te<te_min or te>te_max then extrapolates in log space taking the derivative of the edge and linearly expanding
      REAL*8, INTENT(IN)        :: te, ne, alpha(:, :)
      REAL*8, INTENT(OUT)       :: rate
      REAL*8                    :: te_min = 0.1
      REAL*8                    :: te_max = 2.e4
      REAL*8                    :: ne_min = 1.
      REAL*8                    :: ne_max = 1.e8
      REAL*8                    :: dlograte_dlogte

      ! in EIRENE the density is scaled to 1.e14
      rate = 0.
      ! region 1, where ne is applicable
      IF ((ne >= ne_min) .AND. (ne <= ne_max)) THEN
         IF ((te >= te_min) .AND. (te <= te_max)) THEN
            CALL compute_2D_logeirene_rate(te, ne, alpha, rate)
         ELSEIF (te < te_min) THEN
            CALL compute_2D_logeirene_rate(te_min, ne, alpha, rate)
            CALL compute_dlogeirene_2D_dlogte_rate(te_min, ne, alpha, dlograte_dlogte)
            rate = rate + dlograte_dlogte*(LOG(te) - LOG(te_min))
         ELSEIF (te > te_max) THEN
            CALL compute_2D_logeirene_rate(te_max, ne, alpha, rate)
            CALL compute_dlogeirene_2D_dlogte_rate(te_max, ne, alpha, dlograte_dlogte)
            rate = rate + dlograte_dlogte*(LOG(te) - LOG(te_max))
         END IF
         ! beyond range of ne applicability
      ELSEIF (ne < ne_min) THEN
         ! if te is still applicable
         IF ((te >= te_min) .AND. (te <= te_max)) THEN
            CALL compute_2D_logeirene_rate(te, ne_min, alpha, rate)
            ! if te < te_min
         ELSEIF (te < te_min) THEN
            CALL compute_2D_logeirene_rate(te_min, ne_min, alpha, rate)
            CALL compute_dlogeirene_2D_dlogte_rate(te_min, ne_min, alpha, dlograte_dlogte)
            rate = rate + dlograte_dlogte*(LOG(te) - LOG(te_min))
            ! if te>te_max
         ELSEIF (te > te_max) THEN
            CALL compute_2D_logeirene_rate(te_max, ne_min, alpha, rate)
            CALL compute_dlogeirene_2D_dlogte_rate(te_max, ne_min, alpha, dlograte_dlogte)
            rate = rate + dlograte_dlogte*(LOG(te) - LOG(te_max))
         END IF
         ! if ne>ne_max
      ELSEIF (ne > ne_max) THEN
         IF ((te >= te_min) .AND. (te <= te_max)) THEN
            CALL compute_2D_logeirene_rate(te, ne_max, alpha, rate)
         ELSEIF (te < te_min) THEN
            CALL compute_2D_logeirene_rate(te_min, ne_max, alpha, rate)
            CALL compute_dlogeirene_2D_dlogte_rate(te_min, ne_max, alpha, dlograte_dlogte)
            rate = rate + dlograte_dlogte*(LOG(te) - LOG(te_min))
         ELSEIF (te > te_max) THEN
            CALL compute_2D_logeirene_rate(te_max, ne_max, alpha, rate)
            CALL compute_dlogeirene_2D_dlogte_rate(te_max, ne_max, alpha, dlograte_dlogte)
            rate = rate + dlograte_dlogte*(LOG(te) - LOG(te_max))
         END IF
      END IF
      ! rate is in cm^3/s in EIRENE

      IF (rate < -100) THEN
         rate = 0.0
      ELSE
         rate = EXP(rate)/1.e6
      END IF
   END SUBROUTINE compute_2D_eirene_rate

   SUBROUTINE compute_2D_eirene_rate_du(U1, U4, te, ne, alpha, rate_du)
      REAL*8, INTENT(IN)        :: U1, U4, te, ne, alpha(:, :)
      REAL*8                    :: rate
      REAL*8                    :: te_min = 0.1
      REAL*8                    :: te_max = 2.e4
      REAL*8                    :: ne_min = 1.
      REAL*8                    :: ne_max = 1.e8
      REAL*8                    :: dlograte_dlogne, dlograte_dlogte
      REAL*8, INTENT(OUT)       :: rate_du(:)

      CALL compute_2D_eirene_rate(te, ne, alpha, rate)
      ! in EIRENE the density is scaled to 1.e14
      rate_du = 0.
      dlograte_dlogne = 0.
      dlograte_dlogte = 0.
      IF ((ne >= ne_min) .AND. (ne <= ne_max)) THEN
         IF ((te >= te_min) .AND. (te <= te_max)) THEN
            CALL compute_dlogeirene_2D_dlogne_rate(te, ne, alpha, dlograte_dlogne)
            CALL compute_dlogeirene_2D_dlogte_rate(te, ne, alpha, dlograte_dlogte)
         ELSEIF (te < te_min) THEN
            CALL compute_dlogeirene_2D_dlogne_rate(te_min, ne, alpha, dlograte_dlogne)
            CALL compute_dlogeirene_2D_dlogte_rate(te_min, ne, alpha, dlograte_dlogte)
         ELSEIF (te > te_max) THEN
            CALL compute_dlogeirene_2D_dlogne_rate(te_max, ne, alpha, dlograte_dlogne)
            CALL compute_dlogeirene_2D_dlogte_rate(te_max, ne, alpha, dlograte_dlogte)
         END IF
         ! beyond range of ne applicability (ne derivative is now zero)
      ELSEIF (ne < ne_min) THEN
         ! if te is still applicable
         IF ((te >= te_min) .AND. (te <= te_max)) THEN
            CALL compute_dlogeirene_2D_dlogte_rate(te, ne_min, alpha, dlograte_dlogte)
            ! if te < te_min
         ELSEIF (te < te_min) THEN
            CALL compute_dlogeirene_2D_dlogte_rate(te_min, ne_min, alpha, dlograte_dlogte)
            ! if te>te_max
         ELSEIF (te > te_max) THEN
            CALL compute_dlogeirene_2D_dlogte_rate(te_max, ne_min, alpha, dlograte_dlogte)
         END IF
         ! if ne>ne_max (ne derivative is now zero)
      ELSEIF (ne > ne_max) THEN
         IF ((te >= te_min) .AND. (te <= te_max)) THEN
            CALL compute_dlogeirene_2D_dlogte_rate(te, ne_max, alpha, dlograte_dlogte)
         ELSEIF (te < te_min) THEN
            CALL compute_dlogeirene_2D_dlogte_rate(te_min, ne_max, alpha, dlograte_dlogte)
         ELSEIF (te > te_max) THEN
            CALL compute_dlogeirene_2D_dlogte_rate(te_max, ne_max, alpha, dlograte_dlogte)
         END IF
      END IF
      rate_du(1) = rate_du(1) + dlograte_dlogte*(-1./U1)
      rate_du(1) = rate_du(1) + dlograte_dlogne*(1./U1)
      rate_du(4) = rate_du(4) + dlograte_dlogte*(1./U4)
      rate_du = rate_du*rate
   END SUBROUTINE compute_2D_eirene_rate_du

   SUBROUTINE compute_2D_logeirene_rate(te, ne, alpha, rate)
      ! this routine calculate log (eirene_rate) for given te, ne in log log space
      REAL*8, INTENT(IN)        :: te, ne, alpha(:, :)
      REAL*8, INTENT(OUT)       :: rate
      REAL*8                    :: logte, logne
      INTEGER                   :: i, j
      ! in EIRENE the density is scaled to 1.e14
      rate = 0.
      logte = LOG(te)
      logne = LOG(ne)
      DO j = 1, SIZE(alpha, 2)
         DO i = 1, SIZE(alpha, 1)
            rate = rate + alpha(i, j)*logne**(j - 1)*logte**(i - 1)
         END DO
      END DO
   END SUBROUTINE compute_2D_logeirene_rate

   SUBROUTINE compute_dlogeirene_2D_dlogte_rate(te, ne, alpha, rate)
      ! this routines calculate derivative dlog (eirene_rate)/dlog(te) for given te, ne in log log space
      REAL*8, INTENT(IN)        :: te, ne, alpha(:, :)
      REAL*8, INTENT(OUT)       :: rate
      REAL*8                    :: logte, logne
      INTEGER                   :: i, j
      ! in EIRENE the density is scaled to 1.e14
      rate = 0.
      logte = LOG(te)
      logne = LOG(ne)
      DO j = 1, SIZE(alpha, 2)
         DO i = 2, SIZE(alpha, 1)
            rate = rate + alpha(i, j)*(i - 1)*logne**(j - 1)*logte**(i - 2)
         END DO
      END DO
   END SUBROUTINE compute_dlogeirene_2D_dlogte_rate

   SUBROUTINE compute_dlogeirene_2D_dlogne_rate(te, ne, alpha, rate)
      ! this routine calculate derivative dlog (eirene_rate)/dlog(ne) for given te, ne in log log space
      REAL*8, INTENT(IN)        :: te, ne, alpha(:, :)
      REAL*8, INTENT(OUT)       :: rate
      REAL*8                    :: logte, logne
      INTEGER                   :: i, j
      ! in EIRENE the density is scaled to 1.e14
      rate = 0.
      logte = LOG(te)
      logne = LOG(ne)
      DO j = 2, SIZE(alpha, 2)
         DO i = 1, SIZE(alpha, 1)
            rate = rate + alpha(i, j)*(j - 1)*logne**(j - 2)*logte**(i - 1)
         END DO
      END DO
   END SUBROUTINE compute_dlogeirene_2D_dlogne_rate

   SUBROUTINE compute_sigmaviz(U, sigmaviz)
      REAL*8, INTENT(IN)        :: U(:)
      REAL*8                    :: sigmaviz, U1, U4, T0, te, ne, n0
      REAL*8, PARAMETER         :: tol = 1.e-20  !tolerance for U4 = 3/2*Mref*U1min*te_min/T0

      U1 = U(1)
      U4 = U(4)
      T0 = 50.
      n0 = 1.e19

      IF ((U1 > tol) .AND. (U4 > tol)) THEN ! basically it's a below zero check
         te = T0*2/3./phys%Mref*U4/U1
         ne = n0*U1/1.e14
      ELSE!some low values
         ne = n0*1.e-20/1.e14
         te = 1.e-10
      END IF

      sigmaviz = 0.

      CALL compute_2D_eirene_rate(te, ne, phys%alpha_iz, sigmaviz)
   END SUBROUTINE compute_sigmaviz

   SUBROUTINE compute_dsigmaviz_dU(U, res)
      REAL*8, INTENT(IN)        :: U(:)
      REAL*8                    :: res(:), U1, U4, T0, te, ne, n0
      REAL*8, PARAMETER         :: tol = 1.e-20 !tolerance for U4 = 3/2*Mref*U1min*te_min/T0

      U1 = U(1)
      U4 = U(4)
      T0 = 50.
      n0 = 1.e19

      res = 0.
      IF ((U1 > tol) .AND. (U4 > tol)) THEN ! basically it's a below zero check
         ne = n0*U1/1.e14
         te = T0*2/3./phys%Mref*U4/U1
         CALL compute_2D_eirene_rate_du(U1, U4, te, ne, phys%alpha_iz, res)
      END IF !let non-linear part as zero if negative solutions

   END SUBROUTINE compute_dsigmaviz_dU

   SUBROUTINE compute_sigmavEiz(U, sigmavEiz)
      REAL*8, INTENT(IN)        :: U(:)
      REAL*8                    :: sigmavEiz, U1, U4, T0, te, ne, n0
      REAL*8, PARAMETER         :: tol = 1.e-20  !tolerance for U4 = 3/2*Mref*U1min*te_min/T0
      U1 = U(1)
      U4 = U(4)
      T0 = 50.
      n0 = 1.e19

      IF ((U1 > tol) .AND. (U4 > tol)) THEN ! basically it's a below zero check
         te = T0*2./3./phys%Mref*U4/U1
         ne = n0*U1/1.e14
      ELSE!some low values
         ne = n0*1.e-20/1.e14
         te = 1.e-10
      END IF

      sigmavEiz = 0.

      CALL compute_2D_eirene_rate(te, ne, phys%alpha_energy_iz, sigmavEiz)
   END SUBROUTINE compute_sigmavEiz

   SUBROUTINE compute_dsigmavEiz_dU(U, res)
      REAL*8, INTENT(IN)        :: U(:)
      REAL*8                    :: res(:), U1, U4, T0, te, ne, n0
      REAL*8, PARAMETER         :: tol = 1.e-20 !tolerance for U4 = 3/2*Mref*U1min*te_min/T0
      U1 = U(1)
      U4 = U(4)
      T0 = 50.
      n0 = 1.e19

      res = 0.
      IF ((U1 > tol) .AND. (U4 > tol)) THEN ! basically it's a below zero check
         ne = n0*U1/1.e14
         te = T0*2./3./phys%Mref*U4/U1
         CALL compute_2D_eirene_rate_du(U1, U4, te, ne, phys%alpha_energy_iz, res)
      END IF !let non-linear part as zero if negative solutions

   END SUBROUTINE compute_dsigmavEiz_dU

   ! Neutral-neutral collision reaction rate
   SUBROUTINE compute_sigmavnn(U, sigmavnn)
      REAL*8, INTENT(IN)        :: U(:)
      REAL*8                    :: sigmavnn, U1, U2, U3, T0, ti, n0, kb, e_const
      REAL*8                    :: s0
      REAL, PARAMETER           :: tol = 1.e-10  !tolerance for U4 = 3/2*Mref*U1min*te_min/T0
      U1 = U(1)
      U2 = U(2)
      U3 = U(3)
      T0 = 50.
      n0 = 1.e19
      kb = 1.38064852e-23
      e_const = 1.60217662e-19

      s0 = 5.2958e-11*1.e-6
      ti = T0*2/3./phys%Mref*(U3/U1 - 1./2.*U2**2/U1**2)
      IF (ti .LT. tol) THEN ! basically it's a below zero check
         !some low values
         ti = tol
      END IF

      sigmavnn = 0.

      sigmavnn = s0*(ti*e_const/(1.38064852e-23))**0.25
   END SUBROUTINE compute_sigmavnn

   SUBROUTINE compute_dsigmavnn_dU(U, res)
      REAL*8, INTENT(IN)        :: U(:)
      REAL*8                    :: res(:), U1, U2, U3, T0, ti
      REAL*8, ALLOCATABLE       :: dti_dU(:)
      REAL*8                    :: s0
      REAL, PARAMETER           :: tol = 1.e-10 !tolerance for U4 = 3/2*Mref*U1min*te_min/T0

      ALLOCATE (dti_dU(SIZE(U)))

      U1 = U(1)
      U2 = U(2)
      U3 = U(3)
      T0 = 50.

      s0 = 5.2958e-11*1.e-6

      res = 0.
      dti_dU = 0.
      ti = T0*2/3./phys%Mref*(U3/U1 - 0.5*U2**2/U1**2)
      IF (ti > tol) THEN ! basically it's a below zero check

         dti_dU(1) = dti_dU(1) + 1.*(-U3 + U2**2/U1)/U1**2
         dti_dU(2) = dti_dU(2) - 1.*U2/U1**2
         dti_dU(3) = dti_dU(3) + 1./U1
         dti_dU(:) = dti_dU(:)*T0*2./3./phys%Mref
         res = (0.25*s0/ti**0.75)*dti_dU
      END IF !let non-linear part as zero if negative solutions
   END SUBROUTINE compute_dsigmavnn_dU
   SUBROUTINE compute_sigmavrec(U, sigmavrec)
      REAL*8, INTENT(IN)        :: U(:)
      REAL*8                    :: sigmavrec, U1, U4, T0, te, ne, n0
      REAL*8, PARAMETER         :: tol = 1.e-20  !tolerance for U4 = 3/2*Mref*U1min*te_min/T0
      U1 = U(1)
      U4 = U(4)
      T0 = 50.
      n0 = 1.e19

      IF ((U1 > tol) .AND. (U4 > tol)) THEN ! basically it's a below zero check
         te = T0*2./3./phys%Mref*U4/U1
         ne = n0*U1/1.e14
      ELSE!some low values
         ne = n0*1.e-20/1.e14
         te = 1.e-10
      END IF
      CALL compute_2D_eirene_rate(te, ne, phys%alpha_rec, sigmavrec)
   END SUBROUTINE compute_sigmavrec

   SUBROUTINE compute_dsigmavrec_dU(U, res)
      REAL*8, INTENT(IN)        :: U(:)
      REAL*8                    :: res(:), U1, U4, T0, te, ne, n0
      REAL*8, PARAMETER         :: tol = 1.e-20 !tolerance for U4 = 3/2*Mref*U1min*te_min/T0
      U1 = U(1)
      U4 = U(4)
      T0 = 50.
      n0 = 1.e19

      res = 0.
      IF ((U1 > tol) .AND. (U4 > tol)) THEN ! basically it's a below zero check
         ne = n0*U1/1.e14
         te = T0*2./3./phys%Mref*U4/U1
         CALL compute_2D_eirene_rate_du(U1, U4, te, ne, phys%alpha_rec, res)
      END IF !let non-linear part as zero if negative solutions
   END SUBROUTINE compute_dsigmavrec_dU

   SUBROUTINE compute_sigmavErec(U, sigmavErec)
      REAL*8, INTENT(IN)        :: U(:)
      REAL*8                    :: sigmavErec, U1, U4, T0, te, ne, n0
      REAL*8, PARAMETER         :: tol = 1.e-20  !tolerance for U4 = 3/2*Mref*U1min*te_min/T0
      U1 = U(1)
      U4 = U(4)
      T0 = 50.
      n0 = 1.e19

      IF ((U1 > tol) .AND. (U4 > tol)) THEN ! basically it's a below zero check
         te = T0*2./3./phys%Mref*U4/U1
         ne = n0*U1/1.e14
      ELSE!some low values
         ne = n0*1.e-20/1.e14
         te = 1.e-10
      END IF
      CALL compute_2D_eirene_rate(te, ne, phys%alpha_energy_rec, sigmavErec)
   END SUBROUTINE compute_sigmavErec

   SUBROUTINE compute_dsigmavErec_dU(U, res)
      REAL*8, INTENT(IN)        :: U(:)
      REAL*8                    :: res(:), U1, U4, T0, te, ne, n0
      REAL*8, PARAMETER         :: tol = 1.e-20 !tolerance for U4 = 3/2*Mref*U1min*te_min/T0
      U1 = U(1)
      U4 = U(4)
      T0 = 50.
      n0 = 1.e19

      res = 0.
      IF ((U1 > tol) .AND. (U4 > tol)) THEN ! basically it's a below zero check
         ne = n0*U1/1.e14
         te = T0*2./3./phys%Mref*U4/U1
         CALL compute_2D_eirene_rate_du(U1, U4, te, ne, phys%alpha_energy_rec, res)
      END IF !let non-linear part as zero if negative solutions
   END SUBROUTINE compute_dsigmavErec_dU
#endif
#ifdef MANUELCX
   !ADAS truncated CX
   SUBROUTINE compute_sigmavcx(U, sigmavcx)
      REAL*8, INTENT(IN)        :: U(:)
      REAL*8                    :: sigmavcx, U1, U4, T0, E0
      REAL*8                    :: p1, p2, p3, p4, p5
      REAL*8                    :: logE0
      REAL*8, PARAMETER         :: tol = 1.e-20
      U1 = U(1)
      U4 = U(4)
      T0 = 50.
      IF (U1 < tol) U1 = tol
      IF (U4 < tol) U4 = tol
      !Analytical expression from Hugo Bufferand
      !E0 = (0.5*3.*phys%Mref*U1)/(2.*T0*U4)
      !sigmavcx = (2.5e-15/exp(-0.5))*exp(-E0)
      !Fit log log from ADAS database
      p1 = -0.0006837
      p2 = 0.008004
      p3 = -0.03581
      p4 = 0.4518
      p5 = -32.59
      E0 = T0*2./(3.*phys%Mref)*U4/U1

      !Threshold on Te >= 0.2 eV
      IF (E0 .LE. 0.05) E0 = 0.05
      logE0 = LOG(E0)
      sigmavcx = EXP(p1*logE0**4 + p2*logE0**3 + p3*logE0**2 + p4*logE0 + p5)
   END SUBROUTINE compute_sigmavcx

   SUBROUTINE compute_dsigmavcx_dU(U, res)
      REAL*8, INTENT(IN)        :: U(:)
      REAL*8                    :: res(:), U1, U4, T0, E0
      REAL*8                    :: p1, p2, p3, p4, p5
      REAL*8, PARAMETER         :: tol = 1.e-20
      T0 = 50.
      U1 = U(1)
      U4 = U(4)
      IF (U1 < tol) U1 = tol
      IF (U4 < tol) U4 = tol
      !Analytical expression from Hugo Bufferand
      !E0 = (0.5*3.*phys%Mref*U1)/(2.*T0*U4)
      !res = 0.
      !res(1) = -1./U4
      !res(4) = U1/(U4**2)
      !res = (1.5*phys%Mref/(2.*T0))*(2.5e-15/exp(-0.5))*exp(-E0)*res
      !Fit log log from ADAS database
      p1 = -0.0006837
      p2 = 0.008004
      p3 = -0.03581
      p4 = 0.4518
      p5 = -32.59
      E0 = T0*2./(3.*phys%Mref)*U4/U1
      res = 0.
      !Threshold on Te >= 0.2 eV
      !if (E0 .le. 0.05) E0 = 0.05
      IF (E0 .GE. 0.05) THEN
         res(1) = (4.*p1*LOG(E0)**3 + 3.*p2*LOG(E0)**2 + 2.*p3*LOG(E0) + p4)*(-U4/U1**2)
         res(4) = (4.*p1*LOG(E0)**3 + 3.*p2*LOG(E0)**2 + 2.*p3*LOG(E0) + p4)*1./U1
         res = EXP(p1*LOG(E0)**4 + p2*LOG(E0)**3 + p3*LOG(E0)**2 + p4*LOG(E0) + p5)*U1/U4*res
      END IF
   END SUBROUTINE compute_dsigmavcx_dU
#endif
#ifdef LEGACYCX
   SUBROUTINE compute_sigmavcx(U, sigmavcx)
      REAL*8, INTENT(IN)        :: U(:)
      REAL*8                    :: sigmavcx, U1, U4, T0, E0
      REAL*8                    :: p1, p2, p3, p4, p5
      REAL*8, PARAMETER         :: tol = 1.e-20
      U1 = U(1)
      U4 = U(4)
      T0 = 50.
      IF (U1 < tol) U1 = tol
      IF (U4 < tol) U4 = tol
      !Analytical expression from Hugo Bufferand
      !E0 = (0.5*3.*phys%Mref*U1)/(2.*T0*U4)
      !sigmavcx = (2.5e-15/exp(-0.5))*exp(-E0)

      E0 = (0.5*3.*phys%Mref*U1)/(2.*T0*U4)
      sigmavcx = (2.5e-15/EXP(-0.5))*EXP(-E0)
   END SUBROUTINE compute_sigmavcx

   SUBROUTINE compute_dsigmavcx_dU(U, res)
      REAL*8, INTENT(IN)        :: U(:)
      REAL*8                    :: res(:), U1, U4, T0, E0
      REAL*8                    :: p1, p2, p3, p4, p5
      REAL*8, PARAMETER         :: tol = 1.e-20
      T0 = 50.
      U1 = U(1)
      U4 = U(4)
      IF (U1 < tol) U1 = tol
      IF (U4 < tol) U4 = tol
      !Analytical expression from Hugo Bufferand

      E0 = (0.5*3.*phys%Mref*U1)/(2.*T0*U4)
      res = 0.
      res(1) = -1./U4
      res(4) = U1/(U4**2)
      res = (1.5*phys%Mref/(2.*T0))*(2.5e-15/EXP(-0.5))*EXP(-E0)*res
   END SUBROUTINE compute_dsigmavcx_dU
#endif
#ifdef EXPANDEDCX
   ! These routines use AMUJUEL splines
   SUBROUTINE compute_eirene_1D_rate(ti, alpha, rate)
      ! This routine calculates extrapolated AMJUEL 1D rate (here on ion temperature) for given temperature and coefficients
      REAL*8, INTENT(IN)        :: ti, alpha(:)
      REAL*8, INTENT(OUT)       :: rate
      REAL*8                    :: ti_min = 0.1
      REAL*8                    :: dlograte_dlogti
      rate = 0.
      IF (ti >= ti_min) THEN
         CALL compute_logeirene_1D_rate(ti, alpha, rate)
      ELSE
         CALL compute_logeirene_1D_rate(ti_min, alpha, rate)
         CALL compute_d_logeirene_1D_rate_dlogti(ti_min, alpha, dlograte_dlogti)
         rate = rate + dlograte_dlogti*(LOG(ti) - LOG(ti_min))
      END IF
      ! rates are not higher than 1 m^3/s, if rate is higher than that value, then there is something weird
      IF (rate > 6.*LOG(10.)) THEN
         WRITE (6, *) "Something weird in compute_eirene_te_rate, probably, solution is not good already"
         WRITE (6, *) " ti equal to", ti
         WRITE (6, *) " rate equal to", rate
         STOP
      END IF
      IF (rate < -100) THEN
         rate = 0.0
      ELSE
         rate = EXP(rate)/1.e6
      END IF
   END SUBROUTINE compute_eirene_1D_rate

   SUBROUTINE compute_eirene_1D_rate_du(ti, dti_dU, alpha, res)
      ! This routine calculates extrapolated AMJUEL 1D rate (typically on temperature) for given temperature and coefficients
      REAL*8, INTENT(IN)        :: ti, dti_dU(:), alpha(:)
      REAL*8, INTENT(OUT)       :: res(:)
      REAL*8                    :: ti_min = 0.1
      REAL*8                    :: dlograte_dlogte, rate
      res = 0.

      IF (ti > ti_min) THEN
         CALL compute_eirene_1D_rate(ti, alpha, rate)
         CALL compute_d_logeirene_1D_rate_dlogti(ti, alpha, dlograte_dlogte)
         res(1) = res(1) + dlograte_dlogte*(dti_dU(1)/ti)
         res(2) = res(2) + dlograte_dlogte*(dti_dU(2)/ti)
         res(3) = res(3) + dlograte_dlogte*(dti_dU(3)/ti)
         res = rate*res
      ELSE
         CALL compute_eirene_1D_rate(ti, phys%alpha_cx, rate)
         CALL compute_d_logeirene_1D_rate_dlogti(ti_min, alpha, dlograte_dlogte)
         res(1) = res(1) + dlograte_dlogte*(dti_dU(1)/ti)
         res(2) = res(2) + dlograte_dlogte*(dti_dU(2)/ti)
         res(3) = res(3) + dlograte_dlogte*(dti_dU(3)/ti)
         res = rate*res
      END IF

   END SUBROUTINE compute_eirene_1D_rate_du

   SUBROUTINE compute_logeirene_1D_rate(ti, alpha, rate)
      ! Calculates 1D AMJUEL spline in loglog space
      REAL*8, INTENT(IN)        :: ti, alpha(:)
      REAL*8, INTENT(OUT)       :: rate
      INTEGER                   :: i
      rate = 0.

      DO i = 1, SIZE(alpha, 1)
         rate = rate + alpha(i)*LOG(ti)**(i - 1)
      END DO

   END SUBROUTINE compute_logeirene_1D_rate

   SUBROUTINE compute_d_logeirene_1D_rate_dlogti(ti, alpha, d_log_rate_dti)
      ! calculates derivative of AMJUEL 1D spline in loglog space
      REAL*8, INTENT(IN)        :: ti, alpha(:)
      REAL*8, INTENT(OUT)       :: d_log_rate_dti
      INTEGER                   :: i
      d_log_rate_dti = 0.

      DO i = 2, SIZE(alpha, 1)
         d_log_rate_dti = d_log_rate_dti + (i - 1)*alpha(i)*LOG(ti)**(i - 2)
      END DO
   END SUBROUTINE compute_d_logeirene_1D_rate_dlogti
   SUBROUTINE compute_sigmavcx(U, sigmavcx)
      ! calculates AMJUEL CX rate
      REAL*8, INTENT(IN)        :: U(:)
      REAL*8                    :: sigmavcx, U1, U2, U3, T0, ti
      REAL, PARAMETER           :: tol = 1.e-10 !tolerance for U4 = 3/2*Mref*U1min*te_min/T0
      U1 = U(1)
      U2 = U(2)
      U3 = U(3)
      T0 = 50.

      !if (U1<tol) U1=tol
      !if (U4<tol) then
      ti = T0*2/3./phys%Mref*(U3/U1 - 0.5*U2**2/U1**2)
      IF (ti < tol) THEN ! basically it's a below zero check
         !some low values
         ti = tol
      END IF
      sigmavcx = 0.

      CALL compute_eirene_1D_rate(ti, phys%alpha_cx, sigmavcx)
   END SUBROUTINE compute_sigmavcx

   SUBROUTINE compute_dsigmavcx_dU(U, res)
      ! calculates derivative of AMJUEL CX rate for linearization
      REAL*8, INTENT(IN)        :: U(:)
      REAL*8                    :: res(:), U1, U2, U3, T0, ti
      REAL*8, ALLOCATABLE       :: dti_dU(:)
      REAL, PARAMETER           :: tol = 1.e-10  !tolerance for U4 = 3/2*Mref*U1min*te_min/T0

      ALLOCATE (dti_dU(SIZE(U)))

      T0 = 50.
      U1 = U(1)
      U2 = U(2)
      U3 = U(3)
      res = 0.
      dti_dU = 0.
      ti = T0*2/3./phys%Mref*(U3/U1 - 0.5*U2**2/U1**2)

      IF (ti > tol) THEN
         dti_dU(1) = dti_dU(1) + 1.*(-U3 + U2**2/U1)/U1**2
         dti_dU(2) = dti_dU(2) - 1.*U2/U1**2
         dti_dU(3) = dti_dU(3) + 1./U1
         dti_dU(:) = dti_dU(:)*T0*2./3./phys%Mref
         CALL compute_eirene_1D_rate_dU(ti, dti_dU, phys%alpha_cx, res)
      END IF

   END SUBROUTINE compute_dsigmavcx_dU
#endif

#ifdef NEUTRAL
   SUBROUTINE compute_Dnn_dU(U, Dnn_dU)
      REAL*8, INTENT(IN)        :: U(:)
      REAL*8, INTENT(OUT)       :: Dnn_dU(:)
      REAL*8                    :: Dnn, ti, ti_min = 1e-6
#ifdef DNNSMOOTH
      REAL*8                    :: double_soft_deriv, soft_deriv
#else
      REAL*8                    :: ti_real
#endif
      REAL*8                    :: sigmaviz, sigmavnn, sigmavcx
      REAL*8                    :: dti_du(SIZE(U, 1)), dsigmaviz_dU(SIZE(U, 1)), dsigmavcx_dU(SIZE(U, 1)), dsigmavnn_dU(SIZE(U, 1))
      Dnn_dU(:) = 0.

      !if ((U(3)>=tol) .and. (U(1)>=tol) .and. (U(5)>=tol)) then
      ! calculation of atomic rates
      CALL compute_sigmaviz(U, sigmaviz)
      CALL compute_sigmavnn(U, sigmavnn)
      CALL compute_sigmavcx(U, sigmavcx)
      ! calculation of temperature before limitation
      ti = simpar%refval_temperature*2./(3.*phys%Mref)*(U(3)/U(1) - 1./2.*(U(2)/U(1))**2)
#ifdef DNNSMOOTH
      CALL softplus_deriv(ti, ti_min, soft_deriv)
      CALL softplus(ti, ti_min)
#else
      ti_real = ti
      ti = MAX(ti_min, ti)
#endif
      ! calculation of Dnn before limitation
      Dnn = simpar%refval_charge*ti/(simpar%refval_mass*simpar%refval_density*(U(1)*(sigmaviz + sigmavcx)+ U(5) * sigmavnn))*simpar%refval_time/simpar%refval_length**2
#ifdef DNNSMOOTH
      CALL double_softplus_deriv(Dnn, 10.*phys%diff_n, phys%diff_nn, double_soft_deriv)   !to check the mulptiplier for Dnn_min
#else
      IF ((Dnn > 10.*phys%diff_n) .AND. (Dnn < phys%diff_nn)) THEN
#endif
         ! ti derivative
         dti_du(:) = 0.
#ifndef DNNSMOOTH
         IF (ti_real > ti) THEN
#endif
            dti_du(1) = -U(3)/U(1)**2 + U(2)**2/U(1)**3
            dti_du(2) = -U(2)/U(1)**2
            dti_du(3) = 1./U(1)
            dti_du(:) = dti_du(:)*simpar%refval_temperature*2./(3.*phys%Mref)
#ifndef DNNSMOOTH
         END IF
#endif
         ! atomic rates derivatives
         CALL compute_dsigmaviz_dU(U, dsigmaviz_dU)
         CALL compute_dsigmavnn_dU(U, dsigmavnn_dU)
         CALL compute_dsigmavcx_dU(U, dsigmavcx_dU)

         ! arrange all ingredients
         Dnn_dU(:) = 0.
         ! ti part
         Dnn_dU(:) = Dnn_dU(:)+dti_du(:)*simpar%refval_charge/(simpar%refval_mass*simpar%refval_density*(U(1)*(sigmaviz + sigmavcx)+ U(5) * sigmavnn))
#ifdef DNNSMOOTH
         Dnn_dU(:) = Dnn_dU(:)*soft_deriv
#endif
         ! n part
         Dnn_dU(1) = Dnn_dU(1)-ti*simpar%refval_charge/(simpar%refval_mass*simpar%refval_density * ( U(1) * ( sigmaviz + sigmavcx ) + U(5) * sigmavnn)**2 ) * ( sigmaviz + sigmavcx )
         ! nn part
         Dnn_dU(5) = Dnn_dU(5)-ti*simpar%refval_charge/(simpar%refval_mass*simpar%refval_density * ( U(1) * ( sigmaviz + sigmavcx ) + U(5) * sigmavnn)**2 ) * sigmavnn
         ! atomic rates part
         Dnn_dU(:) = Dnn_dU(:)-ti*simpar%refval_charge/(simpar%refval_mass*simpar%refval_density * ( U(1) * ( sigmaviz + sigmavcx ) + U(5) * sigmavnn)**2 ) * ( U(1) * (dsigmaviz_dU(:)+dsigmavcx_dU(:)) + U(5) * dsigmavnn_dU )

         Dnn_dU(:) = Dnn_dU(:)*simpar%refval_time/simpar%refval_length**2
#ifdef DNNSMOOTH
         Dnn_dU(:) = Dnn_dU(:)*double_soft_deriv
#endif
         !endif
#ifndef DNNSMOOTH
      END IF
#endif

   END SUBROUTINE compute_Dnn_dU
#endif
   ! Neutrals

   SUBROUTINE compute_Tloss(U, Tloss)
      REAL*8, INTENT(IN)        :: U(:)
      REAL*8                    :: Tloss, U1, U4, T0
      REAL*8, PARAMETER         :: tol = 1.e-20
      U1 = U(1)
      U4 = U(4)
      T0 = 50.
      IF (U1 < tol) U1 = tol
      IF (U4 < tol) U4 = tol
      Tloss = 25.+170.*EXP(-(T0*U4)/(3.*phys%Mref*U1))
   END SUBROUTINE compute_Tloss

   SUBROUTINE compute_dTloss_dU(U, res)
      REAL*8, INTENT(IN)        :: U(:)
      REAL*8                    :: res(:), U1, U4, T0
      REAL*8, PARAMETER         :: tol = 1.e-20
      U1 = U(1)
      U4 = U(4)
      T0 = 50.
      IF (U1 < tol) U1 = tol
      IF (U4 < tol) U4 = tol
      res = 0.
      res(1) = U4/(U1**2)
      res(4) = -1./U1
      res = 170.*EXP(-(T0*U4)/(3.*phys%Mref*U1))*(T0/(3.*phys%Mref))*res
   END SUBROUTINE compute_dTloss_dU

   SUBROUTINE compute_Tlossrec(U, Tlossrec)
      REAL*8, INTENT(IN)        :: U(:)
      REAL*8                    :: Tlossrec, U1, U4, T0
      REAL*8, PARAMETER         :: tol = 1.e-20
      U1 = U(1)
      U4 = U(4)
      T0 = 50.
      IF (U1 < tol) U1 = tol
      IF (U4 < tol) U4 = tol
      !Tlossrec = min(250.,8.*exp((2.*U4*T0)/(3.*phys%Mref*U1*9.)))
      Tlossrec = (2.*U4*T0)/(3.*phys%Mref*U1*9.)
      IF (Tlossrec .LE. LOG(250./8.)) THEN
         Tlossrec = 8.*EXP(Tlossrec)
      ELSE
         Tlossrec = 250.
      END IF
   END SUBROUTINE compute_Tlossrec

   SUBROUTINE compute_dTlossrec_dU(U, res)
      REAL*8, INTENT(IN)        :: U(:)
      REAL*8                    :: res(:), U1, U4, T0, Tlossrec
      REAL*8, PARAMETER         :: tol = 1.e-20
      U1 = U(1)
      U4 = U(4)
      T0 = 50.
      IF (U1 < tol) U1 = tol
      IF (U4 < tol) U4 = tol
      res = 0.
      !Tlossrec = 8.*exp((2.*U4*T0)/(3.*phys%Mref*U1*9.))
      !if (Tlossrec .le. 250.) then
      !  res(1) = -U4/(U1**2)
      !  res(4) = 1./U1
      !  res = Tlossrec*((2.*T0)/(27.*phys%Mref))*res
      !endif
      Tlossrec = (2.*U4*T0)/(3.*phys%Mref*U1*9.)
      IF (Tlossrec .LE. LOG(250./8.)) THEN
         res(1) = -U4/(U1**2)
         res(4) = 1./U1
         res = 8.*EXP(Tlossrec)*((2.*T0)/(27.*phys%Mref))*res
      END IF
   END SUBROUTINE compute_dTlossrec_dU

   SUBROUTINE compute_fEiiz(U, fEiiz)
      REAL*8, INTENT(IN)        :: U(:)
      REAL*8                    :: fEiiz, U1, U3, U5
      REAL*8, PARAMETER         :: tol = 1.e-20
      U3 = U(3)
      U5 = U(5)
      U1 = U(1)
      IF (U1 < tol) U1 = tol
      IF (U3 < tol) U3 = tol
      IF (U5 < tol) U5 = tol
      !PSI review
      fEiiz = U5*(U3 - 0.5*U(2)**2/U1)
   END SUBROUTINE compute_fEiiz

   SUBROUTINE compute_dfEiiz_dU(U, res)
      REAL*8, INTENT(IN)        :: U(:)
      REAL*8                    :: res(:), U1, U3, U5
      REAL*8, PARAMETER         :: tol = 1.e-20
      U1 = U(1)
      U3 = U(3)
      U5 = U(5)
      IF (U1 < tol) U1 = tol
      IF (U3 < tol) U3 = tol
      IF (U5 < tol) U5 = tol
      res = 0.
      res(3) = U5
      res(5) = U3
      !PSI review
      res(1) = res(1) + 0.5*U(2)**2/U1**2*U5
      res(2) = -1.*U(2)/U1*U5
      res(5) = res(5) - 0.5*U(2)**2/U1
   END SUBROUTINE compute_dfEiiz_dU

   SUBROUTINE compute_fEirec(U, fEirec)
      REAL*8, INTENT(IN)        :: U(:)
      REAL*8                    :: fEirec, U1, U3
      REAL*8, PARAMETER         :: tol = 1.e-20
      U1 = U(1)
      U3 = U(3)
      IF (U1 < tol) U1 = tol
      IF (U3 < tol) U3 = tol
      fEirec = U1*U3

      fEirec = fEirec
   END SUBROUTINE compute_fEirec

   SUBROUTINE compute_dfEirec_dU(U, res)
      REAL*8, INTENT(IN)        :: U(:)
      REAL*8                    :: res(:), U1, U3
      REAL*8, PARAMETER         :: tol = 1.e-20
      U1 = U(1)
      U3 = U(3)
      IF (U1 < tol) U1 = tol
      IF (U3 < tol) U3 = tol
      res = 0.
      res(1) = U3
      res(3) = U1
   END SUBROUTINE compute_dfEirec_dU

   SUBROUTINE compute_fEicx(U, fEicx)
      REAL*8, INTENT(IN)        :: U(:)
      REAL*8                    :: fEicx, U1, U2, U5
      REAL*8, PARAMETER         :: tol = 1.e-20
      U1 = U(1)
      U2 = U(2)
      U5 = U(5)
      IF (U1 < tol) U1 = tol
      IF (U5 < tol) U5 = tol
      fEicx = (U5*U2**2)/U1*0.5
   END SUBROUTINE compute_fEicx

   SUBROUTINE compute_dfEicx_dU(U, res)
      REAL*8, INTENT(IN)        :: U(:)
      REAL*8                    :: res(:), U1, U2, U5
      REAL*8, PARAMETER         :: tol = 1.e-20
      U1 = U(1)
      U2 = U(2)
      U5 = U(5)
      IF (U1 < tol) U1 = tol
      IF (U5 < tol) U5 = tol
      res = 0.
      res(1) = -U5*(U2/U1)**2
      res(2) = 2.*U5*U2/U1
      res(5) = (U2**2)/U1
      res(:) = res(:)*0.5
   END SUBROUTINE compute_dfEicx_dU
#endif
   !TEMPERATURE

#endif
   !NEUTRAL

   !***********************************************************************
   !
   !    COMPUTATION OF THE STABILIZATION parameter
   !
   !***********************************************************************

   !*******************************************
   ! Compute the stabilization tensor tau
   !*******************************************

   SUBROUTINE computeTauGaussPoints(up, uc, b, n, iel, isext, xy, tau)
      REAL*8, INTENT(IN)        :: up(:), uc(:), b(:), n(:), xy(:)
      REAL*8, INTENT(IN)        :: isext
      INTEGER, INTENT(IN)       ::  iel
      REAL*8, INTENT(OUT)       :: tau(:, :)
#ifdef NEUTRAL
      REAL*8                    :: tau_aux(5), diff_iso(5, 5, 1), diff_ani(5, 5, 1)
#else
      REAL*8                    :: tau_aux(4), diff_iso(4, 4, 1), diff_ani(4, 4, 1)
#endif
      INTEGER                   :: ndim
      REAL*8                    :: bn, bnorm, xyd(1, SIZE(xy)), uu(1, SIZE(uc))
      REAL*8                    :: U1, U2, U3, U4
      REAL*8                    :: cs, tau_conv, hinv, Ti, Te, bn2, Tmin
      U1 = uc(1)
      U2 = uc(2)
      U3 = uc(3)
      U4 = uc(4)

      tau = 0.
      ndim = SIZE(n)
      bn = dot_PRODUCT(b(1:ndim), n)
      bnorm = NORM2(b(1:ndim))
      xyd(1, :) = xy(:)
      uu(1, :) = uc(:)

      CALL setLocalDiff(xyd, uu, diff_iso, diff_ani)

      IF (numer%stab == 2) THEN
         IF (ABS(isext - 1.) .LT. 1e-12) THEN
            ! exterior faces
            tau_aux = ABS((4*uc(2)*bn)/uc(1))
         ELSE
            tau_aux = MAX(ABS(5./3.*up(2)*bn), ABS(0.3*bn*(3*uc(1) + SQRT(ABS(10*uc(3)*uc(1) + 10*uc(4)*uc(1) - 5*uc(2)**2)))/uc(1)))
         END IF
#ifdef TOR3D
         IF (ABS(n(3)) > 0.1) THEN
            ! Poloidal face
            tau_aux(1) = tau_aux(1) + phys%diff_n*refElTor%Ndeg/(numer%tmax*xy(1)/numer%ntor)/phys%lscale
            tau_aux(2) = tau_aux(2) + phys%diff_u*refElTor%Ndeg/(numer%tmax*xy(1)/numer%ntor)/phys%lscale
            tau_aux(3) = tau_aux(3) + (phys%diff_e + ABS(bn)*phys%diff_pari*up(7)**2.5*bnorm/uc(1))*refElTor%Ndeg/(numer%tmax*xy(1)/numer%ntor)/phys%lscale
            tau_aux(4) = tau_aux(4) + (phys%diff_ee + ABS(bn)*phys%diff_pare*up(8)**2.5*bnorm/uc(1))*refElTor%Ndeg/(numer%tmax*xy(1)/numer%ntor)/phys%lscale
#ifdef NEUTRAL
            tau_aux(5) = tau_aux(5) + phys%diff_nn*refElTor%Ndeg/(numer%tmax*xy(1)/numer%ntor)/phys%lscale
#endif
         ELSE
#endif
            ! Toroidal face
            tau_aux(1) = tau_aux(1) + phys%diff_n*refElPol%ndeg/Mesh%elemSize(iel)/phys%lscale
            tau_aux(2) = tau_aux(2) + phys%diff_u*refElPol%ndeg/Mesh%elemSize(iel)/phys%lscale
            tau_aux(3) = tau_aux(3) + (phys%diff_e + ABS(bn)*phys%diff_pari*up(7)**2.5*bnorm/uc(1))*refElPol%ndeg/Mesh%elemSize(iel)/phys%lscale
            tau_aux(4) = tau_aux(4) + (phys%diff_ee + ABS(bn)*phys%diff_pare*up(8)**2.5*bnorm/uc(1))*refElPol%ndeg/Mesh%elemSize(iel)/phys%lscale
#ifdef NEUTRAL
            tau_aux(5) = tau_aux(5) + phys%diff_nn*refElPol%ndeg/Mesh%elemSize(iel)/phys%lscale
#endif
#ifdef TOR3D
         END IF
#endif

      ELSEIF (numer%stab == 3) THEN
         IF (ABS(isext - 1.) .LT. 1e-12) THEN
            ! exterior faces
            tau_aux = MAX(ABS((5*U2 - 2*U2*phys%Gmbohme)/(3*U1)), ABS((5*U2 - 2*U2*phys%Gmbohm)/(3*U1)))
         ELSE
            tau_aux = MAX(ABS((3*U2*bn + 5**(0.5)*bn*(-U2**2 + 2*U1*U3 + 2*U1*U4)**(0.5))/(3*U1)),&
            &abs((3*U2*bn - 5**(0.5)*bn*(-U2**2 + 2*U1*U3 + 2*U1*U4)**(0.5))/(3*U1)),&
            &abs((U2*bn)/U1),&
            &abs((5*U2*bn)/(3*U1)))
         END IF
#ifdef TOR3D
         IF (ABS(n(3)) > 0.1) THEN
            ! Poloidal face
            tau_aux(1) = tau_aux(1) + phys%diff_n*refElTor%Ndeg/(numer%tmax*xy(1)/numer%ntor)/phys%lscale
            tau_aux(2) = tau_aux(2) + phys%diff_u*refElTor%Ndeg/(numer%tmax*xy(1)/numer%ntor)/phys%lscale
            tau_aux(3) = tau_aux(3) + (phys%diff_e + ABS(bn)*phys%diff_pari*up(7)**2.5*bnorm/uc(1))*refElTor%Ndeg/(numer%tmax*xy(1)/numer%ntor)/phys%lscale
            tau_aux(4) = tau_aux(4) + (phys%diff_ee + ABS(bn)*phys%diff_pare*up(8)**2.5*bnorm/uc(1))*refElTor%Ndeg/(numer%tmax*xy(1)/numer%ntor)/phys%lscale
#ifdef NEUTRAL
            tau_aux(5) = tau_aux(5) + phys%diff_nn*refElTor%Ndeg/(numer%tmax*xy(1)/numer%ntor)/phys%lscale
#endif
         ELSE
#endif
            ! Toroidal face
            tau_aux(1) = tau_aux(1) + phys%diff_n*refElPol%ndeg/Mesh%elemSize(iel)/phys%lscale
            tau_aux(2) = tau_aux(2) + phys%diff_u*refElPol%ndeg/Mesh%elemSize(iel)/phys%lscale
            tau_aux(3) = tau_aux(3) + (phys%diff_e + ABS(bn)*phys%diff_pari*up(7)**2.5*bnorm/uc(1))*refElPol%ndeg/Mesh%elemSize(iel)/phys%lscale
            tau_aux(4) = tau_aux(4) + (phys%diff_ee + ABS(bn)*phys%diff_pare*up(8)**2.5*bnorm/uc(1))*refElPol%ndeg/Mesh%elemSize(iel)/phys%lscale
#ifdef NEUTRAL
            tau_aux(5) = tau_aux(5) + phys%diff_nn*refElPol%ndeg/Mesh%elemSize(iel)/phys%lscale
#endif
#ifdef TOR3D
         END IF
#endif

      ELSEIF (numer%stab == 4) THEN
         Tmin = 1.e-3
         cs       = SQRT(MAX(5./3.*phys%Mref*(up(7)+up(8)), 0.))
         tau_conv = ABS(bn)*(ABS(up(2)) + cs)
         Ti = MAX(up(7), Tmin);  Te = MAX(up(8), Tmin)
         bn2 = bn**2

         ! length scale: toroidal-normal face -> toroidal size, else poloidal
#ifdef TOR3D
         IF (ABS(n(3)) > 0.1) THEN      ! (inside #ifdef TOR3D)
            !hinv = refElTor%ndeg/(numer%tmax*xy(1)/numer%ntor)
            hinv = refElTor%ndeg/(xy(1)/numer%ntor)
         ELSE
#endif
            hinv = refElPol%ndeg/Mesh%elemSize(iel)
#ifdef TOR3D
         END IF
#endif

         tau_aux(1) = tau_conv + diff_iso(1,1,1)*hinv
         tau_aux(2) = tau_conv + diff_iso(2,2,1)*hinv
         tau_aux(3) = tau_conv + (diff_iso(3,3,1)*(1.-bn2) + bn2*phys%diff_pari*Ti**2.5*bnorm/uc(1))*hinv
         tau_aux(4) = tau_conv + (diff_iso(4,4,1)*(1.-bn2) + bn2*phys%diff_pare*Te**2.5*bnorm/uc(1))*hinv
#ifdef NEUTRAL
         tau_aux(5) = tau_conv + diff_iso(5,5,1)*hinv
#endif

      ELSEIF (numer%stab == 5) THEN
         tau_aux = MAX(ABS(5./3.*up(2)*bn), ABS(0.3*bn*(3*uc(1) + SQRT(ABS(10*uc(3)*uc(1) + 10*uc(4)*uc(1) - 5*uc(2)**2)))/uc(1)))
#ifdef TOR3D
         IF (ABS(n(3)) > 0.1) THEN
            ! Poloidal face
            tau_aux(1) = tau_aux(1) + phys%diff_n*refElPol%ndeg/Mesh%elemSize(iel)
            tau_aux(2) = tau_aux(2) + phys%diff_u*refElPol%ndeg/Mesh%elemSize(iel)
            tau_aux(3) = tau_aux(3) + phys%diff_e*refElPol%ndeg/Mesh%elemSize(iel) + ABS(bn)*phys%diff_pari*up(7)**2.5*bnorm/uc(1)*refElTor%Ndeg/(1.*xy(1)/numer%ntor)!/phys%lscale
            tau_aux(4) = tau_aux(4) + phys%diff_ee*refElPol%ndeg/Mesh%elemSize(iel) + ABS(bn)*phys%diff_pare*up(8)**2.5*bnorm/uc(1)*refElTor%Ndeg/(1.*xy(1)/numer%ntor)!/phys%lscale

#ifdef NEUTRAL
            tau_aux(5) = phys%diff_nn!numer%tau(5) !tau_aux(5) + diff_iso(5,5,1)
#endif
         ELSE
#endif
            ! Toroidal face
            tau_aux(1) = tau_aux(1) + diff_iso(1, 1, 1)*refElPol%ndeg/Mesh%elemSize(iel)
            tau_aux(2) = tau_aux(2) + diff_iso(2, 2, 1)*refElPol%ndeg/Mesh%elemSize(iel)
            tau_aux(3) = tau_aux(3) + diff_iso(3, 3, 1)*refElPol%ndeg/Mesh%elemSize(iel) + ABS(bn)*phys%diff_pari*(MIN(1.,up(7)))**2.5*bnorm/uc(1)*refElPol%ndeg/Mesh%elemSize(iel)!/phys%lscale
            tau_aux(4) = tau_aux(4) + diff_iso(4, 4, 1)*refElPol%ndeg/Mesh%elemSize(iel) + ABS(bn)*phys%diff_pare*(MIN(1.,up(8)))**2.5*bnorm/uc(1)*refElPol%ndeg/Mesh%elemSize(iel)!/phys%lscale

#ifdef NEUTRAL
            tau_aux(5) = tau_aux(5) + diff_iso(5, 5, 1)*refElPol%ndeg/Mesh%elemSize(iel) !! !numer%tau(5) diff_iso(5,5,1)
#endif
#ifdef TOR3D
         END IF
#endif
      ELSE
         WRITE (6, *) "Wrong stabilization type: ", numer%stab
         STOP
      END IF
      tau(1, 1) = tau_aux(1)
      tau(2, 2) = tau_aux(2)
      tau(3, 3) = tau_aux(3)
      tau(4, 4) = tau_aux(4)
#ifdef NEUTRAL
      tau(5, 5) = tau_aux(5)
#endif
   END SUBROUTINE computeTauGaussPoints

   SUBROUTINE computeTauGaussPoints_matrix(up, uc, b, n, xy, isext, iel, tau)

      REAL*8, INTENT(IN)           :: up(:), uc(:), b(:), n(:), xy(:), isext
      REAL*8, INTENT(OUT)          :: tau(:, :)
      INTEGER, INTENT(IN)          :: iel
      REAL*8, PARAMETER            :: eps = 1e-12
      REAL*8                       :: bn, bnorm

      REAL*8                       :: U1, U2, U3, U4
      REAL*8                       :: t2, t3, t4, t5, t6, t7, t8, t9
      REAL*8                       :: t10, t11, t12, t13, t14, t15, t16, t17, t18, t19
      REAL*8                       :: t20, t21, t22, t23, t24, t25, t26, t27, t28, t29
      REAL*8                       :: t30, t31, t32, t33, t34, t35, t36, t37, t38, t39
      REAL*8                       :: t40, t41, t42, t43, t44, t45, t46, t47, t48, t49
      REAL*8                       :: t50, t51, t52, t53, t54, t55, t56, t57, t58, t59
      REAL*8                       :: t60, t61, t62, t63, t64, t65, t66, t67, t68, t69
      REAL*8                       :: t70, t71, t72, t73, t74, t75, t76, t77, t78, t79, t80
      REAL*8                       :: x, y

      tau = 0.
      bn = dot_PRODUCT(b, n)
      bnorm = NORM2(b)

      x = xy(1)
      y = xy(2)

      U1 = uc(1)
      U2 = uc(2)
      U3 = uc(3)
      U4 = uc(4)

      !************************************
      !
      ! *****     CONVECTIVE PART  ********
      !
      !************************************
      IF (ABS(isext - 1.) .LT. 1e-12) THEN

         !************************************
         !   EXTERIOR FACES
         !************************************
         tau(3, 1) = (1.0D0/U1**2*ABS(U2*bn)*(U1*U3 - U2**2)*(-4.0D0))/ABS(U1)
         tau(3, 2) = (ABS(U2*bn)*(U1*U3*2.0D0 - U2**2*3.0D0)*2.0D0)/(U1*(U2 + eps)*ABS(U1))
         tau(3, 3) = (ABS(U2*bn)*4.0D0)/ABS(U1)

      ELSE
         !************************************
         !   INTERIOR FACES
         !************************************
         t2 = ABS(U1)
         t3 = U1*U3*2.0D0
         t4 = U1*U4*2.0D0
         t5 = U2**2
         !          t6 = t3+t4-t5
         t6 = ABS(t3 + t4 - t5)
         t7 = U2*bn
         t8 = ABS(t7)
         t9 = t5**2
         t10 = U2*bn*3.0D0
         t11 = SQRT(5.0D0)
         t12 = SQRT(t6)
         t13 = bn*t11*t12
         t14 = t10 + t13
         t15 = ABS(t14)
         t16 = t10 - t13
         t17 = ABS(t16)
         t18 = t6**(3.0D0/2.0D0)
         t19 = 1.0D0/t6
         t20 = 1.0D0/t2
         t21 = U2*3.0D0
         t22 = t11*t12
         t23 = U1**2
         t24 = t21 + t22
         t25 = bn*t24
         t26 = ABS(t25)
         t27 = t21 - t22
         t28 = bn*t27
         t29 = ABS(t28)
         t30 = t8*(-6.0D0) + t26 + t29
         t31 = t19*t20*t23*t30*(1.0D0/5.0D0)
         t32 = 1.0D0/U1
         t33 = U1*U3*1.0D1
         t34 = U1*U4*1.0D1
         t51 = t5*9.0D0
         t35 = t33 + t34 - t51
         t36 = 1.0D0/t35
         t37 = U2*t12*5.0D0
         t38 = U1*U3*t11*1.0D1
         t39 = U1*U4*t11*1.0D1
         t40 = U2*t11*t12
         t41 = t3 + t4
         t42 = t2*t6*1.35D2
         t43 = t42 - t2*t41*6.0D1
         t44 = 1.0D0/t43
         t45 = U1*U2*t5*t8*7.2D1
         t46 = U1*U2*t6*t15*1.5D1
         t47 = U1*U2*t6*t17*1.5D1
         t48 = U1*t11*t15*t18*5.0D0
         t49 = U1*t5*t11*t12*t17*4.0D0
         t50 = t19*t44*(t45+t46+t47+t48+t49-U1*t11*t17*t18*5.0D0-U1*U2*t6*t8*9.0D1-U1*U2*t5*t15*1.2D1-U1*U2*t5*t17*1.2D1-U1*t5*t11*t12*t15*4.0D0)
         t52 = U1*U3*5.0D0
         t53 = U1*U4*5.0D0
         t54 = t5*(-4.0D0) + t52 + t53
         t55 = 1.0D0/U1**2
         t56 = t5*7.0D0
         t57 = 1.0D0/t6**(3.0D0/2.0D0)
         t58 = t33 + t34 - t40 - t56
         t59 = t9*1.5D1
         t60 = U3**2
         t61 = t23*t60*5.0D1
         t62 = U3*U4*t23*5.0D1
         t63 = U2*t5*t11*t12*3.0D0
         t65 = U1*U3*t5*5.5D1
         t66 = U1*U4*t5*3.0D1
         t64 = t59 + t61 + t62 + t63 - t65 - t66
         t67 = U2*2.0D0
         t68 = U1*U3*5.0D1
         t69 = U1*U4*5.0D1
         t73 = t5*4.5D1
         t70 = t68 + t69 - t73
         t71 = 1.0D0/t70
         t72 = t22 + t67
         t74 = t59 + t61 + t62 - t63 - t65 - t66
         t75 = t11*t20*t26*t57*t71*t72*t74*(1.0D0/1.5D1)
         t76 = t11*t20*t29*t57*t64*t71*(t22 - t67)*(1.0D0/1.5D1)
         t77 = 1.0D0/SQRT(t6)
         t78 = U1*U4*t12*t26*5.0D0
         t79 = U1*U4*t12*t29*5.0D0
         t80 = U1*U2*U4*t11*t26*2.0D0
         tau(1,1) = (t19*(t8*t9*2.4D1-t9*t15*4.0D0-t9*t17*4.0D0+t6**2*t8*5.0D1-t5*t6*t8*7.0D1+t5*t6*t15*5.0D0+t5*t6*t17*5.0D0-U2*t11*t15*t18*5.0D0+U2*t11*t17*t18*5.0D0+U2*t5*t11*t12*t15*4.0D0-U2*t5*t11*t12*t17*4.0D0))/(t2*t6*9.0D1-t2*t41*4.0D1)
         tau(1, 2) = t19*t20*(U1*U2*t8*(-1.2D1) + U1*U2*t15*2.0D0 + U1*U2*t17*2.0D0 - U1*t11*t12*t15 + U1*t11*t12*t17)*(-1.0D0/1.0D1)
         tau(1, 3) = t31
         tau(1, 4) = t31
         tau(2,1) = U2*t8*t19*t20*t32*t54*(2.0D0/5.0D0)+U2*t11*t19*t20*t29*t32*t36*t58*(t37-t38-t39+t5*t11*1.1D1)*(1.0D0/1.5D2)-U2*t11*t19*t20*t26*t32*t36*(t37+t38+t39-t5*t11*1.1D1)*(t5*(-7.0D0)+t33+t34+t40)*(1.0D0/1.5D2)
         tau(2,2) = t19*t20*(t5*t8*3.6D1-t5*t15*6.0D0+t6*t15*5.0D0-t5*t17*6.0D0+t6*t17*5.0D0+U2*t11*t12*t15-U2*t11*t12*t17)*(1.0D0/3.0D1)
         tau(2, 3) = t50
         tau(2, 4) = t50
         tau(3,1) = t5*t8*t19*t20*t54*t55*(1.0D0/5.0D0)-U4*t5*t8*t20*t32*t36*(2.5D1/3.0D0)+U2*t11*t20*t29*t36*t55*t57*t58*t64*(1.0D0/1.5D2)-U2*t11*t20*t26*t36*t55*t57*(t33+t34+t40-t56)*(t59+t61+t62-U1*U3*t5*5.5D1-U1*U4*t5*3.0D1-U2*t5*t11*t12*3.0D0)*(1.0D0/1.5D2)
         tau(3,2) = t11*t20*t29*t32*t57*t64*(-1.0D0/1.5D2)+t11*t20*t26*t32*t57*(t59+t61+t62-t63-U1*U3*t5*5.5D1-U1*U4*t5*3.0D1)*(1.0D0/1.5D2)+U2*t5*t8*t19*t20*t32*(3.0D0/5.0D0)
         tau(3, 3) = t75 + t76 - t5*t8*t19*t20*(3.0D0/5.0D0) + U1*U4*t8*t20*t36*(5.0D1/3.0D0)
         tau(3, 4) = t75 + t76 - t5*t8*t19*t20*(3.0D0/5.0D0) - t8*t20*t36*(t33 - t51)*(5.0D0/3.0D0)
         tau(4,1) = (t11*t77*(U2*U4*t5*t15*(-1.0D1)+U2*U4*t6*t15*2.5D1+U2*U4*t5*t17*1.0D1-U2*U4*t6*t17*2.5D1-U4*t5*t8*t11*t12*5.0D1+U4*t5*t11*t12*t15*5.0D0+U4*t5*t11*t12*t17*5.0D0)*(-1.0D0/5.0D0))/(U1*t2*t6*5.4D1-U1*t2*t41*2.4D1)
         tau(4, 2) = t20*t77*(U4*t11*t15 - U4*t11*t17)*(1.0D0/6.0D0)
         tau(4, 3) = t20*t36*t77*(t78 + t79 + t80 - U1*U4*t8*t12*5.0D1 - U1*U2*U4*t11*t29*2.0D0)*(1.0D0/3.0D0)
         tau(4, 4) = t20*t36*t77*(t78 + t79 + t80 - t5*t8*t12*4.5D1 + U1*U3*t8*t12*5.0D1 - U1*U2*U4*t11*t29*2.0D0)*(1.0D0/3.0D0)
      END IF

      !************************************
      !
      ! *****     DIFFUSIVE PART  ********
      !
      !************************************
      tau(1, 1) = tau(1, 1) + phys%diff_n*refElPol%ndeg/Mesh%elemSize(iel)/phys%lscale
      tau(2, 2) = tau(2, 2) + phys%diff_u*refElPol%ndeg/Mesh%elemSize(iel)/phys%lscale
      tau(3, 3) = tau(3, 3) + (phys%diff_e + ABS(bn)*phys%diff_pari*up(7)**2.5*bnorm/uc(1))*refElPol%ndeg/Mesh%elemSize(iel)/phys%lscale
      tau(4, 4) = tau(4, 4) + (phys%diff_ee + ABS(bn)*phys%diff_pare*up(8)**2.5*bnorm/uc(1))*refElPol%ndeg/Mesh%elemSize(iel)/phys%lscale

   END SUBROUTINE computeTauGaussPoints_matrix

#ifdef TEMPERATURE
!!!! Routines to apply smoothening on limiting values of neutral diffusion
   SUBROUTINE double_softplus(x, xmin, xmax)
      ! this routine constrains value x between xmin and xmax
      ! using paradigm of softplus function
      ! for xmin it is a typical softplus
      ! f(x) = xmin+width*ln(1+exp((x-xmin)/w)
      ! w here and after = w*xmin(or max), where w is defined inside the function
      ! parameter width states for the region where smoothening is applied xmax+-width*w
      ! for xmax it is somewhat inversed softplus:
      ! f(x) = width*ln(1+exp(xmax/width))-width*ln(1+exp(-(x-xmax)/width))
      ! for x>= xmax+width*w*xmax : f(x)=xmax
      ! for xmax-width*w*xmax<=x<xmax+width*w*xmax : f(x) = w*xmax*ln(1+exp(1/w))-width*w*xmax*ln(1+exp(-(x-xmax)/(w*xmax))
      ! for xmin+width*w*xmin<=x<xmax-width*w*xmax : f(x) = x
      ! for xmin-width*w*xmin<=x<xmin+width*w*xmin : f(x) = xmin + w*xmin*ln(1+exp((x-xmin)/(w*xmin))
      ! x<xmin-width*w*xmin : f(x) = xmin
      REAL*8, INTENT(IN)           :: xmin, xmax
      REAL*8, INTENT(INOUT)        :: x
      REAL*8                       :: w, width
      w = 0.01
      width = 10
      IF (x >= xmax + w*width*xmax) THEN
         x = xmax
      ELSEIF ((x >= xmax - w*width*xmax) .AND. (x < xmax + w*width*xmax)) THEN
         x = xmax - w*xmax*LOG(1 + EXP(-(x - xmax)/(w*xmax)))
         !elseif ((x>=xmin+w*width*xmin) .and. (x<xmax-w*width*xmax)) then
         ! do nothing
      ELSEIF ((x >= xmin - w*width*xmin) .AND. (x < xmin + w*width*xmin)) THEN
         x = xmin + w*xmin*LOG(1 + EXP((x - xmin)/(w*xmin)))
      ELSEIF (x < xmin - w*width*xmin) THEN
         x = xmin
      END IF
   END SUBROUTINE double_softplus

   SUBROUTINE double_softplus_deriv(x, xmin, xmax, deriv)
      ! this calculates dervitive of double_softplus
      ! for x>= xmax+width*w*xmax : f'(x)=0
      ! for xmax-width*w*xmax<=x<xmax+width*w*xmax : f'(x) = 1/(1+exp((x-xmax)/(w*xmax)))
      ! for xmin+width*w*xmin<=x<xmax-width*w*xmax : f'(x) = 1.
      ! for xmin-width*w*xmin<=x<xmin+width*w*xmin : f'(x) = 1/(1+exp(-(x-xmin)/(w*xmin)))
      ! x<xmin-width*w*xmin : f'(x) = 0
      REAL*8, INTENT(IN)           :: x, xmin, xmax
      REAL*8, INTENT(OUT)          :: deriv
      REAL*8                       :: w, width
      w = 0.01
      width = 10
      IF (x >= xmax + w*width*xmax) THEN
         deriv = 0.
      ELSEIF ((x >= xmax - w*width*xmax) .AND. (x < xmax + w*width*xmax)) THEN
         deriv = 1./(1.+EXP((x - xmax)/(w*xmax)))
      ELSEIF ((x >= xmin + w*width*xmin) .AND. (x < xmax - w*width*xmax)) THEN
         deriv = 1.
      ELSEIF ((x >= xmin - w*width*xmin) .AND. (x < xmin + w*width*xmin)) THEN
         deriv = 1./(1.+EXP(-1.*(x - xmin)/(w*xmin)))
         !WRITE(6,*) 'Low diffusion ', x*simpar%refval_diffusion
         !stop

      ELSEIF (x < xmin - w*width*xmin) THEN
         deriv = 0.
      END IF
   END SUBROUTINE double_softplus_deriv

   SUBROUTINE softplus(x, xmin)
      ! this routine limits value x with xmin
      ! using paradigm of softplus function
      ! f(x) = xmin+width*ln(1+exp((x-xmin)/width)
      ! w here and after = w*xmin(or max), where w is defined inside the function
      ! parameter width states for the region where smoothening is applied xmax+-width*w
      ! for x>=xmin-width*w*xmin : f(x) = xmin + w*xmin*ln(1+exp((x-xmin)/(w*xmin))
      ! x<xmin-width*w*xmin : f(x) = xmin
      REAL*8, INTENT(IN)           :: xmin
      REAL*8, INTENT(INOUT)        :: x
      REAL*8                       :: w, width
      w = 0.01
      width = 10
      !if (x>=xmin+w*width.xmin) then
      !  x = x !do nothing
      IF ((x >= xmin - w*width*xmin) .AND. (x < xmin + w*width*xmin)) THEN
         x = xmin + w*xmin*LOG(1 + EXP((x - xmin)/(w*xmin)))
      ELSEIF (x < xmin - w*width*xmin) THEN
         x = xmin
      END IF
   END SUBROUTINE softplus

   SUBROUTINE softplus_deriv(x, xmin, deriv)
      ! this routine calculates derivtiv of softplus
      ! x>=xmin+width*w*xmin: f'(x) = 1.
      ! for xmin-width*w*xmin<=x<xmin+width*w*xmin : f'(x) = 1/(1+exp(-(x-xmin)/(w*xmin)))
      ! x<xmin-width*w*xmin : f'(x) = 0
      REAL*8, INTENT(IN)           :: x, xmin
      REAL*8, INTENT(OUT)          :: deriv
      REAL*8                       :: w, width
      w = 0.01
      width = 10
      IF (x >= xmin + w*width*xmin) THEN
         deriv = 1.
      ELSEIF ((x >= xmin - w*width*xmin) .AND. (x < xmin + w*width*xmin)) THEN
         deriv = 1./(1.+EXP(-1.*(x - xmin)/(w*xmin)))
      ELSEIF (x < xmin - w*width*xmin) THEN
         deriv = 0.
      END IF
   END SUBROUTINE softplus_deriv
   !*******************************************
   ! Compute the terms relative to k equations
   !*******************************************
   SUBROUTINE compute_cs(U, cs)
      ! Sound speed of plasma
      REAL*8, INTENT(IN)           :: U(:)
      REAL*8                       :: U1, U2, U3, U4
      REAL*8, INTENT(OUT)          :: cs
      REAL                         :: tol
      tol = 1.e-20
      U1 = U(1)
      U2 = U(2)
      U3 = U(3)
      U4 = U(4)
      cs = 2./3./U1*(U3 + U4 - 1./2.*U2**2/U1)
      !modification softplus dk
      !if (cs<0.) cs = tol**2
      CALL softplus(cs, tol)
      cs = SQRT(cs)
   END SUBROUTINE compute_cs
   SUBROUTINE compute_dcs_du(U, dcs_du)
      ! Sound speed derivative
      REAL*8, INTENT(IN)           :: U(:)
      REAL*8                       :: U1, U2, U3, U4, cs, cs_real, soft_deriv
      REAL*8, INTENT(OUT)          :: dcs_du(:)
      REAL                         :: tol
      tol = 1.e-20
      U1 = U(1)
      U2 = U(2)
      U3 = U(3)
      U4 = U(4)
      !if (U4 < tol) U4 = tol
      !if (U1 < tol) U1 = tol
      !if (U3 < tol) U3 = tol
      dcs_du = 0.
      !modification softplus dk
      cs_real = 2./3./U1*(U3 + U4 - 1./2.*U2**2/U1)
      CALL softplus_deriv(cs_real, tol, soft_deriv)
      CALL compute_cs(U, cs)
      !if (cs>tol) then
      dcs_du(1) = -1.*(U3 + U4 - U2**2/U1)/U1**2
      dcs_du(2) = -1.*U2/U1**2
      dcs_du(3) = 1./U1
      dcs_du(4) = 1./U1

      dcs_du = dcs_du/3./cs*soft_deriv
      !endif
   END SUBROUTINE compute_dcs_du
#endif

END MODULE physics
