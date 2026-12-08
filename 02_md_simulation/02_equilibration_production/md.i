2 ns NPT MD production segment at 310 K, unrestrained
&cntrl
 imin=0,			! not a minimization run
 irest=1,			! restart simulation from the previous segment
 ntx=5,				! read coordinates and velocities
 nscm=1000,			! reset center-of-mass motion every 1000 steps
 nstlim=1000000, dt=0.002,	! run MD for 2 ns with a timestep of 2 fs
 ntpr=500, ntwx=5000,		! write the energies every 1 ps and the trajectory every 10 ps
 ioutfm=1,			! use binary NetCDF trajectory format (better)
 iwrap=1,			! wrapping will be performed
 ntxo=1,			! ASCII restart file
 ntwr=250000,			! write a restrt file every 0.5 ns
 ntb=2,				! use PBC at constant pressure
 cut=10.0,			! 10 angstrom non-bond cut off
 ntc=2, ntf=2,			! SHAKE on all H
 ntp=1,				! isotropic pressure regulation
 pres0=1.01325,			! reference pressure in bars
 taup=1.0,			! pressure relaxation time (in ps)
 barostat=1,			! Berendsen barostat
 ntt=3,				! temperature regulation using Langevin dynamics
 gamma_ln=2.0,			! Langevin thermostat collision frequency
 tempi=310.0,			! initial thermostat temperature in K
 temp0=310.0,			! final thermostat temperature in K
 ig=-1,				! randomize the seed for the pseudo-random number generator
 ntr=0,				! no positional restraints
 nmropt=0,			! no NMR restraints or weight changes
/
