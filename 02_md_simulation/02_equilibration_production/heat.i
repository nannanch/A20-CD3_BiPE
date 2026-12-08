MD heating of system from 10 K to 310 K over 200 ps (NVT), backbone restrained
&cntrl
 imin=0,					! not a minimization run
 irest=0,					! new run, not a restart
 ntx=1,						! read coordinates but not velocities from the restart file
 nscm=1000,					! reset center-of-mass motion every 1000 steps
 nstlim=100000, dt=0.002,			! run MD for 200 ps with a timestep of 2 fs
 ntpr=500, ntwx=5000,				! write the energies every 1 ps and the trajectory every 10 ps
 ioutfm=1,					! use binary NetCDF trajectory format (better)
 iwrap=0,					! no wrapping will be performed
 ntxo=1,					! ASCII restart file
 ntwr=5000,					! write a restrt file every 10 ps; if negative, files are not overwritten
 ntb=1,						! use PBC at constant volume
 cut=10.0,					! 10 angstrom non-bond cut off
 ntc=2, ntf=2,					! SHAKE on all H
 ntp=0,						! no pressure regulation
 ntt=3,						! temperature regulation using Langevin dynamics
 gamma_ln=5.0,					! Langevin thermostat collision frequency
 ig=-1,						! randomize the seed for the pseudo-random number generator
 ntr=1,						! flag for restraining specified atoms
 restraint_wt=5.0,				! the weight (in kcal/molA2) for the positional restraints
 restraintmask='!:WAT&@CA,N,C,O',		! string that specifies the restrained atoms
 nmropt=1,					! NMR restraints and weight changes read (temperature ramp below)
/
&wt
  TYPE='TEMP0', ISTEP1=0, ISTEP2=100000,	! linear ramp of the target temperature
  VALUE1=10.0, VALUE2=310.0,			! from 10 K to 310 K over the full 200 ps
/
&wt TYPE='END' /
