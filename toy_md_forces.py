#!/usr/bin/env python3

import math

def distance_pbc(box, x1, x2):
    dx = []
    for m in range(3):
        dx.append(x1[m] - x2[m])
        while (dx[m] > box[m]/2):
            dx[m] -= box[m]
        while (dx[m] <= -box[m]/2):
            dx[m] += box[m]
    return dx

def dot_product(x, y):
    xy = 0;
    N  = len(x)
    for i in range(N):
        xy += x[i]*y[i]
    return xy

def inner_product(x):
    return dot_product(x, x)

def bonded_forces(box, coords, elem, conect, force, bond_length, force_const ):
    energy = 0
    for c in conect:
        dx   = distance_pbc(box, coords[c[0]], coords[c[1]])
        dx2  = inner_product(dx)
        dx1  = math.sqrt(dx2)
        bond = elem[c[0]] + "-" + elem[c[1]]
        if (not bond in bond_length or not bond in force_const):
            print("Unknown bond %s. Quitting." % ( bond ) )
            exit(1)
        ddx       = dx1-bond_length[bond]
        ener      = 0.5*force_const[bond]*ddx**2
        energy   += ener
        temporary = -force_const[bond]*ddx/dx1
        for m in range(3):
            force[c[0]][m] += temporary*dx[m]
            force[c[1]][m] -= temporary*dx[m]
    return [ energy, force ]

# Cut-off schemes for the nonbonded interactions
CUTOFF_SCHEMES = [ "shifted-force", "plain" ]

def lennard_jones(r, sigma_ij, epsilon_ij):
    """Return energy V(r) and scalar force -dV/dr of the 12-6 potential."""
    sr6 = (sigma_ij/r)**6
    return [ 4*epsilon_ij*(sr6**2 - sr6), 24*epsilon_ij*(2*sr6**2 - sr6)/r ]

def coulomb(r, qq):
    """Return energy V(r) and scalar force -dV/dr for qq = facel*q_i*q_j."""
    return [ qq/r, qq/r**2 ]

def nonbonded_forces(box, coords, elem, exclude, force, sigma, epsilon, charge,
                     cutoff_scheme = "shifted-force"):
    """Coulomb and Lennard-Jones interactions within a cut-off.

    With cutoff_scheme "plain" the potentials are simply truncated, so the
    energy jumps when a pair crosses the cut-off and is not conserved.
    With "shifted-force" each pair potential V(r) is replaced by
        V(r) - V(rc) + (r - rc)*F(rc),   F = -dV/dr,
    so that both the energy and the force go to zero at the cut-off rc.
    """
    if (not cutoff_scheme in CUTOFF_SCHEMES):
        raise ValueError("Unknown cutoff-scheme '%s', use one of %s" %
                         ( cutoff_scheme, ", ".join(CUTOFF_SCHEMES) ))
    shift  = (cutoff_scheme == "shifted-force")
    energy = 0
    N = len(coords)
    # Physical constant 1/4 pi epsilon_0 in the right MD units
    facel = 138.935458
    rc    = 0.9*min(0.5*box[0], 0.5*min(box[1], box[2]))
    cutoff_squared = rc**2
#    print("cutoff %.2f" % ( rc ) )
    for i in range(N):
        i1 = i+1
        for j in range(i1, N):
            if (not j in exclude[i]):
                dx   = distance_pbc(box, coords[i], coords[j])
                dx2  = inner_product(dx)
                if (dx2 < cutoff_squared):
                    r  = math.sqrt(dx2)
                    qq = facel*charge[elem[i]]*charge[elem[j]]
                    [ V, F ] = coulomb(r, qq)
                    if (shift):
                        [ Vc, Fc ] = coulomb(rc, qq)
                        V += -Vc + (r - rc)*Fc
                        F -= Fc
                    epsilon_ij = math.sqrt(epsilon[elem[i]]*epsilon[elem[j]])
                    if (epsilon_ij > 0):
                        sigma_ij = 0.5*(sigma[elem[i]]+sigma[elem[j]])
                        [ Vlj, Flj ] = lennard_jones(r, sigma_ij, epsilon_ij)
                        if (shift):
                            [ Vc, Fc ] = lennard_jones(rc, sigma_ij, epsilon_ij)
                            Vlj += -Vc + (r - rc)*Fc
                            Flj -= Fc
                        V += Vlj
                        F += Flj
                    energy += V
                    # Force on i is F*dx/r with dx = x_i - x_j
                    for m in range(3):
                        dfm = F*dx[m]/r
                        force[i][m] += dfm
                        force[j][m] -= dfm
    return [ energy, force ]

def calculate_forces(box, coords, elem, conect, exclude, ff,
                     cutoff_scheme = "shifted-force"):
    N = len(coords)
    force = []
    for i in range(N):
        force.append([0.0, 0.0, 0.0])
    [ Vbond, force ]    = bonded_forces(box, coords, elem, conect, force,
                                        ff["bond_length"], ff["bond_force_const"])
    [ Vnonbond, force ] = nonbonded_forces(box, coords, elem, exclude, force,
                                           ff["sigma"], ff["epsilon"], ff["charge"],
                                           cutoff_scheme)
    
    return [ Vbond+Vnonbond, force ]
