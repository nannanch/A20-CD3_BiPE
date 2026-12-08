Minimization 4 of 4: unrestrained minimization of the whole system
&cntrl
 imin=1,		! turn on minimization
 ncyc=1000,		! number of steepest descent steps
 maxcyc=10000,		! total number of minimization cycles
 ntmin=1,		! steepest descent for ncyc steps, then conjugate gradient
 ntx=1,			! coordinates, but no velocities, will be read
 cut=10.0,		! non-bonded cutoff (Angstrom); PME electrostatics beyond
 ntwx=500,		! coordinates written every ntwx steps
 ntpr=50,		! print out energy information every ntpr steps
 ioutfm=1,		! use binary NetCDF trajectory format (better)
 iwrap=0,		! no wrapping will be performed
 ntxo=1,		! ASCII restart file
 ntr=0,			! restraints turned off
 nmropt=0
/
