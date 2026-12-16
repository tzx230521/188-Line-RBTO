# A Flexible 188-Line MATLAB Code for Single-Loop Reliability-Based Topology Optimization

This repository provides MATLAB implementations for reliability-based topology optimization (RBTO). The codes combine the solid isotropic material with penalization (SIMP) method with a single-loop approach (SLA). Modified chaos control (MCC) is used to update the approximate minimum performance target point.

## Repository contents

- `RBTO_.m`: the MMA-based code used for the numerical examples in the paper.
- `RBTO_with_ESIIO.m`: an alternative version using the explicit stable interval iteration optimizer (ESIIO).

Both codes implement the cantilever beam example presented in the paper. The other examples can be implemented by modifying the problem definitions and parameters according to the paper.

## Requirements

- MATLAB
- The MMA solver, required only for `RBTO_.m`

## Running the MMA-based code

The MMA solver is not included in this repository. Please obtain its MATLAB implementation from:

https://www.smoptit.se/

Place the required MMA files in the working directory or add their location to the MATLAB path. Please refer to the original distribution for its terms of use.

Then, run:

```matlab
RBTO_
```

## Running the ESIIO-based code

The ESIIO optimizer is included in `RBTO_with_ESIIO.m`. To run this version, enter:

```matlab
RBTO_with_ESIIO
```

## Reliability analysis settings

The maximum number of reliability iterations and the chaos control factor can be adjusted in the code. These settings allow users to switch between the single-loop approach (SLA) and the performance measure approach (PMA), as well as between modified chaos control (MCC) and the advanced mean value (AMV) method.

## References

If you use the MMA solver, please cite:

Svanberg K (1987) The method of moving asymptotes—a new method for structural optimization. *International Journal for Numerical Methods in Engineering* 24:359–373. https://doi.org/10.1002/nme.1620240207

If you use the ESIIO-based version, please cite:

Yang G, Hao P, Liang Y, Meng Z, Zhang P, Hao B (2026) ESIIO: an efficient explicit stable interval iteration optimizer for continuum topology optimization. *Computer Methods in Applied Mechanics and Engineering* 462:119313. https://doi.org/10.1016/j.cma.2026.119313
