# expansion OUT.RHO

expansion unit cell rho into nx x ny x nz supercell

(0,0,0) will be shifted to the point specified by user as follows


``` bash
>> cat expansion_rho.input
OUT.RHO               # unit cell rho
4, 4, 4               # expansion times
0.5, 0.5, 0.5         # new coo of (0,0,0) point
```

