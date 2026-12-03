#!/usr/bin/env python3
"""Correctness tests for Toy-MD.

Run from the top of the repository with
    python -m unittest discover -s tests -v
"""

import contextlib
import copy
import io
import math
import os
import random
import subprocess
import sys
import tempfile
import unittest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)

from toy_md_files import read_pdb, write_pdb_frame
from toy_md_force_field import read_force_field
from toy_md_forces import (distance_pbc, bonded_forces, nonbonded_forces,
                           calculate_forces, CUTOFF_SCHEMES)
from toy_md_integrate import integrate, put_in_box, compute_lambda_T
from toy_md_params import read_parameters
from toy_md_util import make_angles, make_exclusions, get_temperature

FACEL = 138.935458
EXAMPLES = {"water": ("water.pdb", 3),
            "carbon-dioxide": ("co2.pdb", 3),
            "hydrogen-fluoride": ("hf.pdb", 2)}


def quiet(func, *args):
    """Call func while discarding what it prints."""
    with contextlib.redirect_stdout(io.StringIO()):
        return func(*args)


def zero_forces(n):
    return [[0.0, 0.0, 0.0] for _ in range(n)]


def load_example(name, nmol):
    """Return the first nmol molecules of an example, in its original box."""
    pdb, atoms_per_mol = EXAMPLES[name]
    box, coords, atomnm, resnm, resnr, elem, conect = read_pdb(
        os.path.join(ROOT, name, pdb))
    natoms = nmol * atoms_per_mol
    conect = [c for c in conect if c[0] < natoms and c[1] < natoms]
    conect = quiet(make_angles, conect)
    system = {"box": box, "coords": coords[:natoms], "elem": elem[:natoms],
              "atomnm": atomnm[:natoms], "resnm": resnm[:natoms],
              "resnr": resnr[:natoms], "conect": conect,
              "exclude": quiet(make_exclusions, natoms, conect),
              "ff": quiet(read_force_field,
                          os.path.join(ROOT, name, "force_field.txt"))}
    return system


def total_energy_and_forces(s, coords=None, scheme="shifted-force"):
    return calculate_forces(s["box"], coords or s["coords"], s["elem"],
                            s["conect"], s["exclude"], s["ff"], scheme)


def numerical_forces(energy, coords, h=1e-6):
    """Centred-difference forces -dE/dx."""
    forces = zero_forces(len(coords))
    for i in range(len(coords)):
        for m in range(3):
            cp = copy.deepcopy(coords)
            cp[i][m] += h
            cm = copy.deepcopy(coords)
            cm[i][m] -= h
            forces[i][m] = -(energy(cp) - energy(cm)) / (2 * h)
    return forces


class TestGeometry(unittest.TestCase):
    def test_distance_pbc_minimum_image(self):
        box = [2.0, 3.0, 4.0]
        dx = distance_pbc(box, [1.9, 0.1, 3.9], [0.1, 2.9, 0.1])
        for got, ref in zip(dx, [-0.2, 0.2, -0.2]):
            self.assertAlmostEqual(got, ref)

    def test_distance_pbc_antisymmetric(self):
        random.seed(3)
        box = [2.0, 2.5, 3.0]
        for _ in range(100):
            x1 = [random.uniform(0, b) for b in box]
            x2 = [random.uniform(0, b) for b in box]
            d12 = distance_pbc(box, x1, x2)
            d21 = distance_pbc(box, x2, x1)
            for m in range(3):
                self.assertLessEqual(abs(d12[m]), box[m] / 2 + 1e-12)
                # Exactly half a box is the only case that may not flip
                if abs(abs(d12[m]) - box[m] / 2) > 1e-9:
                    self.assertAlmostEqual(d12[m], -d21[m])


class TestPairPotentials(unittest.TestCase):
    box = [5.0, 5.0, 5.0]

    rc = 0.9 * 0.5 * box[0]

    def pair(self, r, sigma, epsilon, charge, scheme="plain"):
        coords = [[r, 0.0, 0.0], [0.0, 0.0, 0.0]]
        return nonbonded_forces(self.box, coords, ["A", "A"], [[], []],
                                zero_forces(2), {"A": sigma},
                                {"A": epsilon}, {"A": charge}, scheme)

    def test_coulomb(self):
        r = 0.35
        energy, force = self.pair(r, 0.3, 0.0, 1.0)
        self.assertAlmostEqual(energy, FACEL / r, places=6)
        self.assertAlmostEqual(force[0][0], FACEL / r**2, places=6)
        self.assertAlmostEqual(force[1][0], -FACEL / r**2, places=6)

    def test_coulomb_attraction(self):
        coords = [[0.4, 0.0, 0.0], [0.0, 0.0, 0.0]]
        energy, force = nonbonded_forces(
            self.box, coords, ["A", "B"], [[], []], zero_forces(2),
            {"A": 0.3, "B": 0.3}, {"A": 0.0, "B": 0.0},
            {"A": 1.0, "B": -1.0}, "plain")
        self.assertLess(energy, 0)
        self.assertLess(force[0][0], 0)

    def test_lennard_jones_minimum(self):
        sigma, epsilon = 0.3, 0.5
        rmin = 2**(1 / 6) * sigma
        energy, force = self.pair(rmin, sigma, epsilon, 0.0)
        self.assertAlmostEqual(energy, -epsilon, places=10)
        self.assertAlmostEqual(force[0][0], 0.0, places=8)

    def test_lennard_jones_value(self):
        sigma, epsilon, r = 0.3, 0.5, 0.35
        energy, force = self.pair(r, sigma, epsilon, 0.0)
        sr6 = (sigma / r)**6
        self.assertAlmostEqual(energy, 4 * epsilon * (sr6**2 - sr6))
        self.assertAlmostEqual(force[0][0],
                               24 * epsilon * (2 * sr6**2 - sr6) / r)
        # Repulsive inside the minimum, attractive outside
        self.assertGreater(self.pair(0.3, sigma, epsilon, 0.0)[1][0][0], 0)
        self.assertLess(self.pair(0.4, sigma, epsilon, 0.0)[1][0][0], 0)

    def test_combination_rules(self):
        r = 0.4
        coords = [[r, 0.0, 0.0], [0.0, 0.0, 0.0]]
        energy, _ = nonbonded_forces(
            self.box, coords, ["A", "B"], [[], []], zero_forces(2),
            {"A": 0.3, "B": 0.4}, {"A": 0.5, "B": 0.8},
            {"A": 0.0, "B": 0.0}, "plain")
        sr6 = (0.35 / r)**6
        self.assertAlmostEqual(energy,
                               4 * math.sqrt(0.4) * (sr6**2 - sr6))

    def test_exclusions(self):
        coords = [[0.2, 0.0, 0.0], [0.0, 0.0, 0.0]]
        energy, force = nonbonded_forces(
            self.box, coords, ["A", "A"], [[1], [0]], zero_forces(2),
            {"A": 0.3}, {"A": 0.5}, {"A": 1.0})
        self.assertEqual(energy, 0)
        self.assertEqual(force, zero_forces(2))

    def test_cutoff(self):
        # The cut-off is 0.9 times half the smallest box edge
        for scheme in CUTOFF_SCHEMES:
            with self.subTest(scheme=scheme):
                self.assertEqual(
                    self.pair(self.rc + 0.01, 0.3, 0.5, 1.0, scheme)[0], 0)
                self.assertNotEqual(
                    self.pair(self.rc - 0.01, 0.3, 0.5, 1.0, scheme)[0], 0)

    def test_plain_cutoff_jumps(self):
        energy, force = self.pair(self.rc - 1e-9, 0.3, 0.5, 1.0)
        self.assertAlmostEqual(energy, FACEL / self.rc, places=4)
        self.assertAlmostEqual(force[0][0], FACEL / self.rc**2, places=4)

    def test_shifted_force_vanishes_at_cutoff(self):
        for charge, epsilon in [(1.0, 0.0), (0.0, 0.5), (0.5, 0.8)]:
            with self.subTest(charge=charge, epsilon=epsilon):
                energy, force = self.pair(self.rc - 1e-7, 0.3, epsilon,
                                          charge, "shifted-force")
                self.assertAlmostEqual(energy, 0.0, places=9)
                self.assertAlmostEqual(force[0][0], 0.0, places=5)

    def test_shifted_force_formula(self):
        # V_sf(r) = V(r) - V(rc) + (r - rc) F(rc), F_sf(r) = F(r) - F(rc)
        sigma, epsilon, q = 0.3, 0.5, 0.7
        rc = self.rc

        def lj(r):
            sr6 = (sigma / r)**6
            return (4 * epsilon * (sr6**2 - sr6),
                    24 * epsilon * (2 * sr6**2 - sr6) / r)

        def coul(r):
            return (FACEL * q * q / r, FACEL * q * q / r**2)

        for r in [0.28, 0.35, 0.8, 1.5, 2.2]:
            with self.subTest(r=r):
                energy, force = self.pair(r, sigma, epsilon, q,
                                          "shifted-force")
                v = lj(r)[0] + coul(r)[0]
                vc = lj(rc)[0] + coul(rc)[0]
                f = lj(r)[1] + coul(r)[1]
                fc = lj(rc)[1] + coul(rc)[1]
                self.assertAlmostEqual(energy, v - vc + (r - rc) * fc,
                                       places=8)
                self.assertAlmostEqual(force[0][0], f - fc, places=8)

    def test_unknown_scheme(self):
        with self.assertRaises(ValueError):
            self.pair(0.4, 0.3, 0.5, 1.0, "cut-and-pray")

    def test_harmonic_bond(self):
        b0, kb, r = 0.1, 4.0e5, 0.11
        coords = [[r, 0.0, 0.0], [0.0, 0.0, 0.0]]
        energy, force = bonded_forces(self.box, coords, ["A", "B"],
                                      [[0, 1]], zero_forces(2),
                                      {"A-B": b0}, {"A-B": kb})
        self.assertAlmostEqual(energy, 0.5 * kb * (r - b0)**2)
        self.assertAlmostEqual(force[0][0], -kb * (r - b0))
        self.assertAlmostEqual(force[1][0], kb * (r - b0))


class TestForcesAreGradients(unittest.TestCase):
    """Forces must equal minus the gradient of the energy."""

    def assertForcesClose(self, analytic, numerical, rtol=1e-5, atol=1e-4):
        for i, (fa, fn) in enumerate(zip(analytic, numerical)):
            for m in range(3):
                self.assertLessEqual(
                    abs(fa[m] - fn[m]), atol + rtol * abs(fn[m]),
                    "atom %d dim %d: analytic %g numerical %g" %
                    (i, m, fa[m], fn[m]))

    def test_random_nonbonded(self):
        random.seed(1)
        box = [2.0, 2.0, 2.0]
        sigma = {"A": 0.3, "B": 0.25}
        epsilon = {"A": 0.5, "B": 0.3}
        charge = {"A": 0.4, "B": -0.4}
        # Keep atoms apart so the energy is well behaved
        coords = []
        while len(coords) < 8:
            x = [random.uniform(0, 2.0) for _ in range(3)]
            if all(math.sqrt(sum(d * d for d in distance_pbc(box, x, y)))
                   > 0.25 for y in coords):
                coords.append(x)
        elem = ["A", "B"] * 4
        exclude = [[] for _ in coords]

        for scheme in CUTOFF_SCHEMES:
            with self.subTest(scheme=scheme):
                def run(c):
                    return nonbonded_forces(box, c, elem, exclude,
                                            zero_forces(len(c)), sigma,
                                            epsilon, charge, scheme)
                _, force = run(coords)
                self.assertForcesClose(
                    force, numerical_forces(lambda c: run(c)[0], coords))

    def test_examples(self):
        for name in EXAMPLES:
            for scheme in CUTOFF_SCHEMES:
                with self.subTest(example=name, scheme=scheme):
                    s = load_example(name, 4)
                    _, force = total_energy_and_forces(s, None, scheme)
                    self.assertForcesClose(
                        force,
                        numerical_forces(
                            lambda c: total_energy_and_forces(s, c,
                                                              scheme)[0],
                            s["coords"], h=1e-6))

    def test_newtons_third_law(self):
        for name in EXAMPLES:
            with self.subTest(example=name):
                s = load_example(name, 10)
                _, force = total_energy_and_forces(s)
                for m in range(3):
                    self.assertAlmostEqual(sum(f[m] for f in force), 0.0,
                                           places=6)


class TestTopology(unittest.TestCase):
    def test_water_angles_and_exclusions(self):
        s = load_example("water", 5)
        # Two O-H bonds plus the H-H "angle" bond per molecule
        self.assertEqual(len(s["conect"]), 15)
        for i in range(15):
            mol = i // 3
            expected = sorted(set(range(3 * mol, 3 * mol + 3)) - {i})
            self.assertEqual(sorted(s["exclude"][i]), expected)

    def test_force_fields_complete(self):
        for name in EXAMPLES:
            with self.subTest(example=name):
                s = load_example(name, 2)
                for e in set(s["elem"]):
                    for key in ["sigma", "epsilon", "charge", "mass"]:
                        self.assertIn(e, s["ff"][key])
                for a, b in s["conect"]:
                    bond = s["elem"][a] + "-" + s["elem"][b]
                    self.assertIn(bond, s["ff"]["bond_length"])

    def test_molecules_are_neutral(self):
        for name in EXAMPLES:
            with self.subTest(example=name):
                s = load_example(name, 1)
                q = sum(s["ff"]["charge"][e] for e in s["elem"])
                self.assertAlmostEqual(q, 0.0)

    def test_parameters(self):
        for name in EXAMPLES:
            with self.subTest(example=name):
                p = read_parameters(os.path.join(ROOT, name, "params.txt"))
                for key in ["number-of-steps", "time-step", "temperature",
                            "output-frequency", "tau-T", "cutoff-scheme"]:
                    self.assertIn(key, p)
                self.assertIn(p["cutoff-scheme"], CUTOFF_SCHEMES)


class TestIntegration(unittest.TestCase):
    def test_free_particle(self):
        coords = [[0.0, 0.0, 0.0]]
        vel = [[1.0, 2.0, 3.0]]
        ekin, coords, vel = integrate([5, 5, 5], coords, vel,
                                      zero_forces(1), [2.0], 0.1, 1.0)
        self.assertAlmostEqual(ekin, 0.5 * 2.0 * 14.0)
        for got, ref in zip(coords[0], [0.1, 0.2, 0.3]):
            self.assertAlmostEqual(got, ref)

    def test_kinetic_energy_at_full_step(self):
        # Ekin is from the average of the two half-step velocities
        vel = [[1.0, 0.0, 0.0]]
        ekin, _, vel = integrate([5, 5, 5], [[0.0, 0.0, 0.0]], vel,
                                 [[2.0, 0.0, 0.0]], [1.0], 0.5, 1.0)
        self.assertAlmostEqual(vel[0][0], 2.0)
        self.assertAlmostEqual(ekin, 0.5 * 1.5**2)

    def test_harmonic_oscillator_energy(self):
        # Leap-frog keeps the energy of a harmonic oscillator bounded
        k, mass, dt = 100.0, 1.0, 0.01
        x, v = [[1.0, 0.0, 0.0]], [[0.0, 0.0, 0.0]]
        energies = []
        for _ in range(2000):
            x_old = x[0][0]
            v_old = v[0][0]
            f = [[-k * x_old, 0.0, 0.0]]
            _, x, v = integrate([100, 100, 100], x, v, f, [mass], dt, 1.0)
            # Full-step velocity at x_old from the two half-step velocities
            vfull = 0.5 * (v_old + v[0][0])
            energies.append(0.5 * mass * vfull**2 + 0.5 * k * x_old**2)
        self.assertLess(max(energies) - min(energies), 0.01 * energies[0])

    def run_nve(self, s, dt, nsteps, scheme="shifted-force"):
        """Return the total energy at each step of an NVE run."""
        masses = [s["ff"]["mass"][e] for e in s["elem"]]
        coords = copy.deepcopy(s["coords"])
        vel = zero_forces(len(coords))
        random.seed(7)
        for v, mass in zip(vel, masses):
            for m in range(3):
                v[m] = random.gauss(0, math.sqrt(0.0083145 * 300 / mass))
        etot = []
        for _ in range(nsteps):
            epot, force = total_energy_and_forces(s, coords, scheme)
            ekin, coords, vel = integrate(s["box"], coords, vel, force,
                                          masses, dt, 1.0)
            etot.append(epot + ekin)
        return etot

    def test_energy_conservation_water(self):
        # Pairs cross the cut-off in this box; with the shifted-force
        # cut-off energy and forces are continuous, so energy is conserved.
        s = load_example("water", 4)
        spread = {}
        for dt in [0.0002, 0.0001]:
            etot = self.run_nve(s, dt, int(round(0.1 / dt)))
            spread[dt] = max(etot) - min(etot)
            drift = abs(etot[-1] - etot[0])
            self.assertLess(drift, 0.5, "dt %g drift %g" % (dt, drift))
            self.assertLess(spread[dt], 1.0, "dt %g spread %g" %
                            (dt, spread[dt]))
        # Second-order integrator: halving dt divides the error by four
        ratio = spread[0.0002] / spread[0.0001]
        self.assertTrue(3.0 < ratio < 5.0, "error ratio %g" % ratio)

    def test_plain_cutoff_not_conserving(self):
        # The truncated potential makes the energy jump at the cut-off,
        # unless the box is so large that no pair reaches it.
        s = load_example("water", 4)
        etot = self.run_nve(s, 0.0002, 500, "plain")
        self.assertGreater(max(etot) - min(etot), 10.0)
        s["box"] = [10.0, 10.0, 10.0]
        etot = self.run_nve(s, 0.0002, 500, "plain")
        self.assertLess(max(etot) - min(etot), 1.0)

    def test_berendsen_lambda(self):
        self.assertEqual(compute_lambda_T(0, 300, 0.001, 0.1), 1)
        self.assertEqual(compute_lambda_T(300, 300, 0.001, 0), 1)
        self.assertAlmostEqual(compute_lambda_T(300, 300, 0.001, 0.1), 1.0)
        self.assertGreater(compute_lambda_T(200, 300, 0.001, 0.1), 1.0)
        self.assertLess(compute_lambda_T(400, 300, 0.001, 0.1), 1.0)

    def test_temperature(self):
        natoms, T = 10, 300.0
        ekin = 1.5 * natoms * 0.00831415 * T
        self.assertAlmostEqual(get_temperature(natoms, ekin), T)

    def test_put_in_box(self):
        box = [2.0, 2.0, 2.0]
        coords = [[2.1, 0.5, -0.1], [2.3, 0.5, -0.2]]
        put_in_box(box, [0, 0], coords)
        for got, ref in zip(coords[0], [0.1, 0.5, 1.9]):
            self.assertAlmostEqual(got, ref)
        for got, ref in zip(coords[1], [0.3, 0.5, 1.8]):
            self.assertAlmostEqual(got, ref)


class TestFiles(unittest.TestCase):
    def test_pdb_round_trip(self):
        s = load_example("water", 3)
        conect = [c for c in s["conect"]
                  if s["elem"][c[0]] != s["elem"][c[1]]]
        with tempfile.TemporaryDirectory() as tmp:
            fn = os.path.join(tmp, "out.pdb")
            with open(fn, "w", encoding="utf-8") as f:
                write_pdb_frame(f, 0, s["box"], s["coords"], s["atomnm"],
                                s["resnm"], s["resnr"], s["elem"], conect)
            box, coords, atomnm, resnm, resnr, elem, conect2 = read_pdb(fn)
        for a, b in zip(box, s["box"]):
            self.assertAlmostEqual(a, b, places=3)
        for xa, xb in zip(coords, s["coords"]):
            for a, b in zip(xa, xb):
                self.assertAlmostEqual(a, b, places=3)
        self.assertEqual(elem, s["elem"])
        self.assertEqual(resnr, s["resnr"])
        self.assertEqual(conect2, conect)


class TestProgram(unittest.TestCase):
    def test_short_run(self):
        """Run toy_md.py for a few steps on a small water box."""
        s = load_example("water", 8)
        conect = [c for c in s["conect"]
                  if s["elem"][c[0]] != s["elem"][c[1]]]
        with tempfile.TemporaryDirectory() as tmp:
            pdb = os.path.join(tmp, "small.pdb")
            with open(pdb, "w", encoding="utf-8") as f:
                write_pdb_frame(f, 0, s["box"], s["coords"], s["atomnm"],
                                s["resnm"], s["resnr"], s["elem"], conect)
            params = os.path.join(tmp, "params.txt")
            with open(params, "w", encoding="utf-8") as f:
                f.write("number-of-steps 20\ntime-step 0.0002\n"
                        "temperature 300\ntau-T 0\noutput-frequency 1\n"
                        "cutoff-scheme shifted-force\n")
            result = subprocess.run(
                [sys.executable, os.path.join(ROOT, "toy_md.py"),
                 "-c", pdb, "-p", params,
                 "-ff", os.path.join(ROOT, "water", "force_field.txt"),
                 "-o", os.path.join(tmp, "traj.pdb"),
                 "-w", os.path.join(tmp, "final.pdb")],
                cwd=tmp, capture_output=True, text=True, timeout=300)
            self.assertEqual(result.returncode, 0, result.stderr)
            steps = [l for l in result.stdout.splitlines()
                     if l.startswith("Step:")]
            self.assertEqual(len(steps), 20)
            etot = []
            for line in steps:
                # "Step: n Epot x Ekin x Etot x T x lambda x"
                for word in line.split()[1::2]:
                    self.assertTrue(math.isfinite(float(word)), line)
                etot.append(float(line.split()[7]))
            # No thermostat (tau-T 0), so the total energy is conserved
            self.assertLess(max(etot) - min(etot), 2.0, str(etot))
            self.assertTrue(os.path.exists(os.path.join(tmp, "final.pdb")))


if __name__ == "__main__":
    unittest.main()
