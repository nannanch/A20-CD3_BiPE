500 ps NPT MD equilibration of system with weaker backbone restraint
&cntrl
 imin=0,				! not a minimization run
 irest=1,				! restart simulation, continuing from eq1
 ntx=5,					! read coordinates and velocities
 nscm=1000,				! reset center-of-mass motion every 1000 steps
 nstlim=250000, dt=0.002,		! run MD for 500 ps with a timestep of 2 fs
 ntpr=500, ntwx=5000,			! write the energies every 1 ps and the trajectory every 10 ps
 ioutfm=1,				! use binary NetCDF trajectory format (better)
 iwrap=0,				! wrapping will not be performed
 ntxo=1,				! ASCII restart file
 ntwr=250000,				! write a restrt file at the end of the run
 ntb=2,					! use PBC at constant pressure
 cut=10.0,				! 10 angstrom non-bond cut off
 ntc=2, ntf=2,				! SHAKE on all H
 ntp=1,					! isotropic pressure regulation
 pres0=1.01325,				! reference pressure in bars
 taup=1.0,				! pressure relaxation time (in ps)
 barostat=1,				! Berendsen barostat
 ntt=3,					! temperature regulation using Langevin dynamics
 gamma_ln=2.0,				! Langevin thermostat collision frequency
 tempi=310.0,				! initial thermostat temperature in K
 temp0=310.0,				! final thermostat temperature in K
 ig=-1,                 		! randomize the seed for the pseudo-random number generator
 ntr=1,                 		! flag for restraining specified atoms
 restraint_wt=2.0,			! the weight (in kcal/molA2) for the positional restraints
 restraintmask='!:WAT&@CA,N,C,O',	! string that specifies the restrained atoms
 nmropt=0,				! no NMR restraints or weight changes
/
