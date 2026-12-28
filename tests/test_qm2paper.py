"""python3 -m unittest discover -s tests"""
import base64
import contextlib
import csv
import gzip
import html.parser
import io
import itertools
import json
import math
import os
import random
import re
import shlex
import shutil
import signal
import socket
import struct
import subprocess
import sys
import tempfile
import threading
import time
import unicodedata
import unittest
import unittest.mock
import urllib.error
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
import zipfile

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, 'data')
sys.path.insert(0, os.path.dirname(HERE))
import qm2paper as qp

NO_BROWSER = shlex.quote(sys.executable.replace('\\', '/')) + ' --version %s'     # for BROWSER: nothing opens on the computer that runs the tests


def job(name, n=0):
    return qp.read_file(os.path.join(DATA, name + '.gz'))[n]


def text_of(page):
    """The text of a page, with usual spaces."""
    return re.sub('<[^>]+>', '', page).replace('\xa0', ' ')


class Case(unittest.TestCase):
    maxDiff = 600

    def val(self, got, want, line, tol=5e-10):
        """The number is right and points at the line it was read from."""
        self.assertIsNotNone(got)
        self.assertAlmostEqual(float(got), want, delta=tol)
        self.assertEqual(got.src.line, line)


WATER = [(8, 0., 0., .1193), (1, 0., .7632, -.4770), (1, 0., -.7632, -.4770)]


def turned(atoms, angle=.7, shift=(1., 2., 3.)):
    """The same molecule, rotated about z and moved."""
    c, s = math.cos(angle), math.sin(angle)
    return [(z, c * x - s * y + shift[0], s * x + c * y + shift[1], w + shift[2]) for z, x, y, w in atoms]


def gau(path, E, route='# b3lyp/6-31g(d)', atoms=WATER, freqs=(), ZPE=None, dH=None, dG=None, nbf=19, charge=0, mult=1,
        eps=None, end=True, extra='', T=298.15, P=1., label='RB3LYP', post=(), start=()):
    """Write a short output with the lines Gaussian 16 prints. start: the geometry an optimisation began with."""
    rule = ' ' + '-' * 70
    out = [' Entering Gaussian System, Link 0=g16', ' Gaussian 16, Revision C.01,', rule]
    out += [' ' + route[k:k + 70] for k in range(0, len(route), 70)]
    out += [rule, ' Charge = %2d Multiplicity = %d' % (charge, mult)] + ([extra] if extra else [])
    for shape in (start, atoms) if start else (atoms,):
        out += ['                         Standard orientation:', rule, ' Center     Atomic      Atomic             Coordinates (Angstroms)',
                ' Number     Number       Type             X           Y           Z', rule]
        out += ['%7d %10d           0     %11.6f %11.6f %11.6f' % ((k + 1,) + tuple(a)) for k, a in enumerate(shape)] + [rule]
    out += [' %5d basis functions,    36 primitive gaussians,    19 cartesian basis functions' % nbf]
    if eps:
        out += [' Model                : PCM.', ' Solvent              : Water, Eps=  %.6f Eps(inf)=   1.777849' % eps, ' SMD-Coulomb cavity']
    for e in E if isinstance(E, (list, tuple)) else [E]:
        out.append(' SCF Done:  E(%s) =  %.10f     A.U. after    9 cycles' % (label, e))
    out += post
    last = E[-1] if isinstance(E, (list, tuple)) else E
    if 'opt' in route and end:
        out.append(' Optimization completed.')
    for k in range(0, len(freqs), 3):
        out += [' Frequencies -- ' + ''.join('%11.4f            ' % f for f in freqs[k:k + 3]),
                ' IR Inten    -- ' + ''.join('%11.4f            ' % (10 + k) for _ in freqs[k:k + 3])]
    if ZPE is not None:
        out += [' Temperature   %7.3f Kelvin.  Pressure %9.5f Atm.' % (T, P),
                ' Zero-point correction=                           %.6f (Hartree/Particle)' % ZPE,
                ' Thermal correction to Enthalpy=                  %.6f' % dH, ' Thermal correction to Gibbs Free Energy=         %.6f' % dG,
                ' Sum of electronic and zero-point Energies=            %.6f' % (last + ZPE),
                ' Sum of electronic and thermal Enthalpies=             %.6f' % (last + dH),
                ' Sum of electronic and thermal Free Energies=          %.6f' % (last + dG)]
    out.append(' Normal termination of Gaussian 16 at Mon Jan  1 00:00:00 2024.' if end else '')
    os.makedirs(os.path.dirname(path) or '.', exist_ok=True)
    with open(path, 'w', encoding='utf-8') as f:
        f.write('\n'.join(out) + '\n')
    return path


class Folder(Case):
    """A test that writes its own outputs."""

    def setUp(self):
        self.dir = tempfile.mkdtemp()
        self.addCleanup(shutil.rmtree, self.dir, ignore_errors=True)

    def at(self, *name):
        return os.path.join(self.dir, *name)

    def read(self, *name):
        with open(self.at(*name), encoding='utf-8') as f:
            return f.read()


class GaussianRoute(Folder):
    def level(self, route, **k):
        j = qp.read_file(gau(self.at('a.log'), -76.4, route, **k))[0]
        return j.method, j.basis, j.disp, j.opt, j.ts, j.freq, j.special

    def test_method_and_basis_anywhere_in_the_route(self):
        self.assertEqual(self.level('#p gfinput iop(6/7=3) iop(3/33=1) #B3LYP/6-31G* #SP')[:2], ('B3LYP', '6-31G(d)'))
        self.assertEqual(self.level('# opt=(calcfc,ts,noeigentest) freq uwb97xd/def2tzvp')[:2], ('ωB97X-D', 'def2-TZVP'))

    def test_what_the_job_is(self):
        self.assertEqual(self.level('# opt=(calcfc,ts,noeigentest) freq b3lyp/6-31g(d) empiricaldispersion=gd3bj')[2:],
                         ('D3(BJ)', True, True, False, ''))
        self.assertEqual(self.level('# irc=calcfc b3lyp/6-31g(d)')[-1], 'IRC path')
        self.assertEqual(self.level('# b3lyp/6-31g(d) opt=modredundant',
                                    extra=' The following ModRedundant input section has been read:\n D 1 2 3 4 S 12 30.000')[-1], 'scan')

    def test_word_cut_by_the_line_width_is_put_back(self):
        route = '# opt=(calcfc,tight) freq=noraman integral=ultrafine empiricaldispersion=gd3bj m062x/6-311+g(2d,p)'
        self.assertEqual(self.level(route)[:3], ('M06-2X', '6-311+G(2d,p)', 'D3(BJ)'))


class BeyondSCF(Folder):
    """Gaussian prints correlated, composite and ONIOM energies in lines of their own; the SCF energy is not the one asked for."""
    MP = [' E2 =    -0.2104399146D+00 EUMP2 =    -0.76230000000000D+02', ' E3=       -0.41000000D-02        EUMP3=      -0.76234000000D+02',
          ' E4(DQ)=   -0.20000000D-02        UMP4(DQ)=   -0.76236000000D+02', ' E4(SDQ)=  -0.30000000D-02        UMP4(SDQ)=  -0.76237000000D+02']
    MP4 = MP + [' E4(SDTQ)= -0.80000000D-02        UMP4(SDTQ)= -0.76242000000D+02']
    CC = MP + [' DE(Corr)= -0.21900000     E(CORR)=     -76.238900000     Delta=-3.61D-08', ' Wavefunction amplitudes converged. E(Corr)=     -76.239000000',
               ' T4(CCSD)= -0.50000000D-02', ' T5(CCSD)=  0.10000000D-03', ' CCSD(T)= -0.76244000000D+02']

    def one(self, route, post, label='RHF'):
        return qp.read_file(gau(self.at('a.log'), -76.02, '# ' + route, label=label, post=post))[0]

    def test_options_are_not_part_of_the_method(self):
        for route, post, name, E in (
                ('mp2/6-31g(d)', self.MP, 'MP2', -76.23), ('mp2(full)/6-31g(d)', self.MP, 'MP2(full)', -76.23), ('mp2=full/6-31g(d)', self.MP, 'MP2(full)', -76.23),
                ('mp2(fc)/6-31g(d)', self.MP, 'MP2', -76.23), ('mp2=(full,semidirect) 6-31g(d)', self.MP, 'MP2(full)', -76.23), ('romp2/6-31g(d)', self.MP, 'MP2', -76.23),
                ('mp3/6-31g(d)', self.MP, 'MP3', -76.234), ('mp4/6-31g(d)', self.MP4, 'MP4', -76.242), ('mp4(sdtq)/6-31g(d)', self.MP4, 'MP4', -76.242),
                ('mp4(sdq)/6-31g(d)', self.MP4, 'MP4(SDQ)', -76.237), ('mp4sdq/6-31g(d)', self.MP, 'MP4(SDQ)', -76.237), ('mp4dq/6-31g(d)', self.MP, 'MP4(DQ)', -76.236),
                ('ccsd(t)/cc-pvtz', self.CC, 'CCSD(T)', -76.244), ('ccsd(t,full)/cc-pvtz', self.CC, 'CCSD(T,full)', -76.244), ('ccsd(t,t1diag)/cc-pvtz', self.CC, 'CCSD(T)', -76.244),
                ('ccsd=(t)/cc-pvtz', self.CC, 'CCSD(T)', -76.244), ('ccsd(t)=fc/cc-pvtz', self.CC, 'CCSD(T)', -76.244), ('ccsd/cc-pvtz', self.CC, 'CCSD', -76.239),
                ('ccsd(t1diag)/cc-pvtz', self.CC, 'CCSD', -76.239), ('uccsd(t)/cc-pvtz', self.CC, 'CCSD(T)', -76.244)):
            j = self.one(route, post)
            self.assertEqual((j.name, float(j.E)), (name, E), route)
            if '/' in route:
                self.assertIn(j.basis, ('6-31G(d)', 'cc-pVTZ'))

    def test_double_hybrids(self):
        for word, tag, name in (('b2plyp', 'B2PLYP', 'B2PLYP'), ('b2plypd', 'B2PLYPD', 'B2PLYP-D'), ('b2plypd3', 'B2PLYPD3', 'B2PLYP-D3(BJ)'), ('mpw2plyp', 'MPW2PLYP', 'mPW2PLYP'),
                                ('dsdpbep86', 'DSDPBEP86', 'DSD-PBEP86'), ('pbeqidh', 'PBEQIDH', 'PBE-QIDH'), ('new2plyp', 'NEW2PLYP', 'new2plyp')):
            j = self.one(word + '/def2tzvp', [' E2(%s) =    -0.1504399146D+00 E(%s) =    -0.76430000000000D+02' % (tag, tag)], 'R' + tag)
            self.assertEqual((j.name, float(j.E)), (name, -76.43), word)

    def test_a_job_without_the_energy_of_its_method_is_left_out(self):
        for route, why in (('casscf(2,2)/6-31g(d)', 'no CASSCF energy found'), ('mp4/6-31g(d)', 'no MP4 energy found'), ('new=(option)/6-31g(d)', 'no new=(option) energy found'),
                           ('cis=(nstates=3)/6-31g(d)', 'excited-state job')):
            good, left = qp.read_jobs(gau(self.at('a.log'), -76.02, '# ' + route, label='RHF', post=self.MP[:1]))
            self.assertEqual((good, [x.why for x in left]), ([], [why]), route)

    def test_oniom(self):
        j = self.one('oniom(b3lyp/6-31g(d):pm6:uff)=embedcharge opt', [' ONIOM: extrapolated energy =     -76.512300000000'], 'RB3LYP')
        self.assertEqual((qp.level_text(j), float(j.E)), ('ONIOM(B3LYP/6-31G(d):PM6:UFF)', -76.5123))
        self.assertTrue(j.opt)

    def test_counterpoise(self):
        """Of the energies of complex and fragments, the one that counts is the corrected one."""
        path = gau(self.at('a.log'), [-152.8, -76.41, -76.40, -76.39, -76.38], '# b3lyp/6-31g(d) counterpoise=2', WATER + turned(WATER),
                   post=[' Counterpoise corrected energy =    -152.795000000000', ' BSSE energy =       0.005000000000'])
        j = qp.read_file(path)[0]
        self.assertEqual((float(j.E), j.formula, j.name), (-152.795, 'H4O2', 'B3LYP'))
        g = qp.load({'folder': self.dir}).sets[0]
        self.assertIn('counterpoise', qp.compose(qp.load(self.dir)).text())
        self.assertEqual(float(g.states[0].E), -152.795)


class Composite(Folder):
    """CBS-QB3, G4 and others run several jobs in one file and print their totals at the end."""

    def write(self, name, e, freqs, word='cbs-qb3', tag='CBS-QB3', gap=' ', steps=('mp2/cbsb3 cbsextrap=(nmin=10,minpop)',), end=True, at=0.):
        atoms = stretch(WATER, at)
        a = gau(self.at('a'), e, '# ' + word, atoms, label='RB3LYP')
        b = gau(self.at('b'), e, '#N Geom=AllCheck Guess=TCheck SCRF=Check GenChk RB3LYP/CBSB7 Freq', atoms, freqs, .02, .024, -.003)
        text = self.read('a').replace(' Normal termination', ' Optimization completed.\n Normal termination') + self.read('b')
        for k, step in enumerate(steps):
            total = [' Temperature=               298.150000 Pressure=                      1.000000',
                     ' E(ZPE)=                      0.019800 E(Thermal)=                    0.022600',
                     ' %s%s(0 K)=             %.6f %s Energy=              %.6f' % (tag, gap, e - .5 + .0198, tag, e - .5 + .0226),
                     ' %s Enthalpy=          %.6f %s Free Energy=         %.6f' % (tag, e - .5 + .0235, tag, e - .5 + .002)]
            gau(self.at('c'), e - .4, '#N Geom=AllCheck Guess=TCheck SCRF=Check ' + step, atoms, label='RHF', end=end, post=total if k == len(steps) - 1 and end else [])
            text += self.read('c')
        for x in 'abc':
            os.remove(self.at(x))
        with open(self.at(name), 'w') as f:
            f.write(text)

    def test_totals_of_the_recipe(self):
        self.write('R.log', -76.4, [1600., 3700., 3800.])
        jobs, left = qp.read_jobs(self.at('R.log'))
        self.assertEqual((len(jobs), left), (1, []))
        j = jobs[0]
        self.assertEqual((qp.level_text(j), j.opt, j.freq, len(j.freqs), j.formula), ('CBS-QB3', True, True, 3, 'H2O'))
        for a, want in (('E0', -76.8802), ('H', -76.8765), ('G', -76.898), ('E', -76.9), ('ZPE', .0198), ('T', 298.15)):
            self.assertAlmostEqual(float(getattr(j, a)), want, 6, a)
        self.assertEqual(self.read('R.log').splitlines()[j.G.src.line - 1].split()[-1], '%.6f' % j.G)

    def test_a_reaction_with_composite_energies(self):
        self.write('R.log', -76.4, [1600., 3700., 3800.])
        self.write('TS.log', -76.34, [-900., 3700., 3800.], at=.2)
        self.write('P.log', -76.41, [1500., 3700., 3800.], at=.4)
        p = qp.load(self.dir)
        g = p.sets[0]
        self.assertEqual((g.level, g.energy, p.left), ('CBS-QB3', 'G', []))
        self.assertEqual([(s.label, round(s.dE, 1)) for s in g.states], [('R', 0.), ('TS', 37.7), ('P', -6.3)])
        text = qp.compose(p).text()
        self.assertIn('CBS-QB3', text)
        self.assertNotIn('cbsb', text.lower())

    def test_other_recipes(self):
        for word, tag, gap, name in (('g4', 'G4', '', 'G4'), ('g4mp2', 'G4MP2', '', 'G4(MP2)'), ('g3b3', 'G3B3', '', 'G3B3'), ('g3', 'G3', '', 'G3'), ('cbs-apno', 'CBS-APNO', ' ', 'CBS-APNO')):
            self.write('R.log', -76.4, [1600., 3700., 3800.], word, tag, gap)
            (j,), left = qp.read_jobs(self.at('R.log'))
            self.assertEqual((j.name, round(j.G, 6)), (name, -76.898), word)

    def test_temperature_of_the_frequency_job(self):
        self.write('R.log', -76.4, [1600., 3700., 3800.])
        text = re.sub(r' Temperature= .*\n', '', self.read('R.log'))
        with open(self.at('R.log'), 'w') as f:
            f.write(text)
        (j,), _ = qp.read_jobs(self.at('R.log'))
        self.assertEqual((float(j.T), round(j.G, 6)), (298.15, -76.898))

    def test_a_recipe_that_stopped_early_is_left_out(self):
        self.write('R.log', -76.4, [1600., 3700., 3800.], end=False)
        good, left = qp.read_jobs(self.at('R.log'))
        self.assertEqual((good, [x.why for x in left]), ([], ['stops before the end of the calculation']))


class Gaussian(Case):
    def test_frequency_job(self):
        j = job('gaussian16_freq.out')
        self.assertEqual((j.program, j.version), ('Gaussian 16', 'Revision A.03'))
        self.assertEqual((j.method, j.basis, j.nbf), ('B3LYP', 'STO-3G', 60))
        self.assertEqual((j.formula, j.charge, j.mult, len(j.atoms)), ('C10H10', 0, 1, 20))
        self.val(j.E, -382.308266602, 457)
        self.val(j.ZPE, 0.177132, 2054)
        self.val(j.dH, 0.186960, 2056)
        self.val(j.dG, 0.143352, 2057)
        self.val(j.E0, -382.131135, 2058)
        self.val(j.H, -382.121307, 2060)
        self.val(j.G, -382.164915, 2061)
        self.val(j.S, 91.781, 2065)
        self.val(j.T, 298.15, 2006)
        self.val(j.homo, -0.15308, 554)
        self.val(j.lumo, 0.03742, 555)
        self.assertEqual((len(j.freqs), len(j.ir)), (54, 54))   # hpmodes prints every mode twice
        self.val(j.freqs[0], 53.1981, 1518)
        self.assertEqual((j.nimag, j.freq, j.opt, j.done), (0, True, False, True))

    def test_optimisation_keeps_last_geometry_and_energy(self):
        j = job('gaussian16_opt.out')
        self.val(j.E, -382.308266602, 2785)
        self.assertEqual(len(j.steps), 5)
        self.assertEqual((j.opt, j.converged, j.freq), (True, True, False))
        self.assertEqual(j.atoms_line, 3168)

    def test_implicit_solvent(self):
        j = job('gaussian16_smd.log')
        self.assertEqual((j.method, j.basis), ('HF', 'STO-3G'))
        self.assertEqual((j.solvent.model, j.solvent.name), ('SMD', 'toluene'))
        self.assertAlmostEqual(j.solvent.eps, 2.3741)

    def test_correlated_energy_wins_over_scf(self):
        self.val(job('gaussian16_ccsdt.log').E, -75.017760422, 437)
        self.val(job('gaussian16_mp2.log').E, -75.002282127454, 342)
        self.assertEqual(job('gaussian16_ccsdt.log').method, 'CCSD(T)')

    def test_dispersion(self):
        j = job('gaussian16_d3.out')
        self.assertEqual((j.method, j.disp), ('BP86', 'D3'))


class OtherGaussians(Folder):
    """Gaussian under Windows, and what older versions print in another way."""

    def test_thermochemistry_of_a_single_atom(self):
        """It has no vibrations, so no frequencies are printed."""
        for route in ('# freq b3lyp/6-31g(d)', '# opt freq b3lyp/6-31g(d)'):
            gau(self.at('F.log'), -99.86, route, [(9, 0., 0., 0.)], mult=2, ZPE=0., dH=.00236, dG=-.01485)
            (j,), _ = qp.read_jobs(self.at('F.log'))
            self.assertEqual((j.freq, j.freqs, j.dG, j.G), (True, [], -.01485, -99.87485))

    def changed(self, *pairs, **k):
        """All jobs of a short output in which some lines were replaced."""
        path = gau(self.at('a.log'), k.pop('E', -76.02), k.pop('route', '# b3lyp/6-31g(d)'), **k)
        text = self.read('a.log')
        for old, new in pairs:
            self.assertIn(old, text)
            text = text.replace(old, new)
        with open(path, 'w', encoding='utf-8') as f:
            f.write(text)
        return qp.read_jobs(path)

    def test_windows(self):
        """The line 'Entering Gaussian System' is missing there."""
        years = ' Copyright (c) 1988,1990,1992,1993,1995,1998,2003,2009, Gaussian, Inc.\n                  All Rights Reserved.\n  \n'
        for head in (' Entering Link 1 = C:\\G16W\\l1.exe PID=      7764.\n  \n' + years, ' Entering Link 1 = c:\\program files\\G09W\\l1.exe PID=       560.',
                     years + ' This is part of the Gaussian(R) 09 program.  It is based on', years + ' This is the Gaussian(R) 03 program.  It is based on the'):
            jobs, left = self.changed((' Entering Gaussian System, Link 0=g16', head))
            self.assertEqual(([(j.program, j.name, float(j.E)) for j in jobs], left), ([('Gaussian 16', 'B3LYP', -76.02)], []))

    def test_energies_with_an_exponent(self):
        """0.349527236288E-01 is not 0.3495."""
        for number, want in (('0.349527236288E-01', .0349527236288), ('0.349527236288D-01', .0349527236288), ('-0.7602D+02', -76.02)):
            (j,), left = self.changed(('SCF Done:  E(RAM1) =  -76.0200000000', 'SCF Done:  E(RAM1) =  ' + number), route='# am1', label='RAM1')
            self.assertEqual((j.name, float(j.E), left), ('AM1', want, []))

    def test_semiempirical_energy_of_gaussian_03(self):
        (j,), left = self.changed((' SCF Done:  E(RAM1) =  -76.0200000000     A.U. after    9 cycles', ' Energy=    0.172272018655 NIter=  14.'), route='# AM1 SP', label='RAM1')
        self.assertEqual((j.name, float(j.E), left), ('AM1', .172272018655, []))

    def test_correlated_energies_of_gaussian_98_and_03(self):
        """They write E for the exponent, and the last cycle has no line of its own."""
        mp = [' E2 =    -0.3795333653E-01 EUMP2 =    -0.75002282127824E+02', ' E3=       -0.10518804E-01        EUMP3=      -0.75012800931E+02',
              ' E4(DQ)=   -0.31002165E-02        UMP4(DQ)=   -0.75015901148E+02', ' E4(SDQ)=  -0.32127250E-02        UMP4(SDQ)=  -0.75016013656E+02']
        cc = mp + [' DE(Corr)= -0.48169987E-01 E(CORR)=     -75.012498779    ', ' DE(Corr)= -0.53354812E-01 E(CORR)=     -75.017683604     Delta= 6.92E-07',
                   ' DE(Corr)= -0.53354848E-01 E(CORR)=     -75.017683640     Delta=-3.61E-08', ' Largest amplitude= 8.18E-02']
        old = [' DE(CORR)= -0.70450040D+00        E(CORR)=    -0.22551589334D+03', ' DE(CORR)= -0.73101336D+00        E(CORR)=    -0.22554240630D+03']
        for route, post, name, E in (('mp2/sto-3g', mp, 'MP2', -75.002282127824), ('mp3/sto-3g', mp, 'MP3', -75.012800931), ('mp4sdq/sto-3g', mp, 'MP4(SDQ)', -75.016013656),
                                     ('ccsd(t)/sto-3g', cc + [' CCSD(T)= -0.75017760423E+02'], 'CCSD(T)', -75.017760423), ('ccsd/sto-3g', cc, 'CCSD', -75.01768364),
                                     ('ccd/sto-3g', cc, 'CCD', -75.01768364), ('qcisd/sto-3g', old, 'QCISD', -225.5424063),
                                     ('mp5/sto-3g', mp + [' DEMP5 =  -0.11048815933E-02 MP5 =  -0.75017172935E+02'], 'MP5', -75.017172935)):
            (j,), left = self.changed(route='# ' + route, post=post, label='RHF')
            self.assertEqual((j.name, float(j.E), left), (name, E, []), route)

    def test_every_step_of_an_optimisation_has_one_coupled_cluster_energy(self):
        cycle = ' DE(Corr)= -0.5E-01 E(CORR)=     %.9f     Delta=-7.79E-05'
        (j,), left = self.changed(route='# ccsd/sto-3g opt', label='RHF', post=[cycle % -75.1, cycle % -75.2, ' SCF Done:  E(RHF) =  -74.9     A.U. after    9 cycles', cycle % -75.3, cycle % -75.4])
        self.assertEqual(([float(x) for x in j.steps], float(j.E), left), ([-75.2, -75.4], -75.4, []))

    def test_coordinates_without_atomic_types(self):
        """The table looks like this after 'Follow symmetry'."""
        (j,), _ = self.changed(('           0     ', '                 '))
        self.assertEqual((j.formula, [round(x, 4) for x in j.atoms[1][1:]]), ('H2O', [0., .7632, -.477]))

    def test_ten_unpaired_electrons_and_the_count_of_functions(self):
        """There is no blank in 'Multiplicity =10', and Gaussian 98 writes no comma after 'basis functions'."""
        (j,), _ = self.changed((' Charge =  0 Multiplicity = 10', ' Charge = -3 Multiplicity =10'), ('    19 basis functions,    36 primitive gaussians,    19 cartesian basis functions', '     9 basis functions       15 primitive gaussians'), mult=10)
        self.assertEqual((j.charge, j.mult, j.nbf), (-3, 10, 9))

    def test_orbital_energies_without_a_leading_zero(self):
        rows = [' Alpha  occ. eigenvalues --  -15.97508  -1.31700   -.98991', ' Alpha virt. eigenvalues --    -.13980   -.10638    .00556']
        (j,), _ = self.changed(post=rows)
        self.assertEqual((j.homo, j.lumo), (-.98991, -.1398))

    def test_a_counterpoise_job_ends_with_the_fragments(self):
        """The count of functions is that of the complex; the last orbitals are not."""
        rows = [' Alpha  occ. eigenvalues --  -19.1  -0.30000', ' Alpha virt. eigenvalues --    0.10000', '     9 basis functions,    18 primitive gaussians,     9 cartesian basis functions', ' Alpha  occ. eigenvalues --  -19.1  -0.20000',
                ' Alpha virt. eigenvalues --    0.20000', ' Counterpoise corrected energy =    -152.795000000000']
        (j,), _ = self.changed(route='# b3lyp/6-31g(d) counterpoise=2', E=[-152.8, -76.4, -76.39], atoms=WATER + turned(WATER), post=rows, nbf=38)
        self.assertEqual((float(j.E), j.nbf, j.homo, j.lumo), (-152.795, 38, None, None))

    def test_an_intensity_too_large_to_print(self):
        """Without it the others would stand next to the wrong modes."""
        good = self.changed(route='# b3lyp/6-31g(d) freq', freqs=[1600., 3700., 3800., 3900.], ZPE=.02, dH=.024, dG=-.003)[0][0]
        self.assertEqual((len(good.freqs), len(good.ir)), (4, 4))
        (j,), left = self.changed((' IR Inten    --     10.0000                10.0000                10.0000', ' IR Inten    --     10.0000            ***********                10.0000'),
                                  route='# b3lyp/6-31g(d) freq', freqs=[1600., 3700., 3800., 3900.], ZPE=.02, dH=.024, dG=-.003)
        self.assertEqual((len(j.freqs), j.ir, left), (4, [], []))


class Orca(Case):
    def test_frequency_job_v5(self):
        j = job('orca5_freq.out')
        self.assertEqual((j.program, j.version), ('ORCA', '5.0.1'))
        self.assertEqual((j.method, j.basis, j.nbf), ('B3LYP', 'STO-3G', 60))
        self.assertEqual((j.formula, j.charge, j.mult), ('C10H10', 0, 1))
        self.val(j.E, -382.055108614160, 1150)
        self.val(j.ZPE, 0.17701962, 2133)
        self.val(j.H, -381.86823907, 2158)
        self.val(j.G, -381.91112705, 2217)
        self.val(j.T, 298.15, 2049)
        self.val(j.homo, -0.149394, 883)
        self.val(j.lumo, 0.041148, 884)
        self.assertEqual((len(j.freqs), len(j.ir), j.nimag), (54, 54, 0))
        self.assertAlmostEqual(j.freqs[0], 45.66)
        self.assertAlmostEqual(j.ir[8], 6.13)
        self.assertTrue(j.done and j.freq and j.qrrho)

    def test_frequency_job_v6(self):
        j = job('orca6_freq.out')
        self.assertEqual(j.version, '6.0.1')
        self.val(j.E, -382.055107107616, 1232)
        self.val(j.G, -381.91114546, 2127)
        self.assertEqual((len(j.freqs), len(j.ir)), (54, 54))
        self.assertAlmostEqual(j.freqs[0], 43.87)

    def test_optimisation(self):
        j = job('orca6_opt.out')
        self.val(j.E, -382.055133399486, 7157)
        self.assertEqual((j.opt, j.converged, j.freq), (True, True, False))
        self.assertEqual(j.atoms_line, 4565)

    def test_solvent_dispersion_and_correlated(self):
        j = job('orca6_smd.log')
        self.assertEqual((j.method, j.solvent.model, j.solvent.name), ('HF', 'SMD', 'toluene'))
        self.val(job('orca6_ccsdt.out').E, -75.013556305763, 995)
        self.assertEqual(job('orca6_ccsdt.out').method, 'CCSD(T)')
        self.assertEqual((job('orca5_d3.out').method, job('orca5_d3.out').disp), ('BP86', 'D3'))

    def test_spin(self):
        j = job('orca5_uks.out')
        self.val(j.s2, 0.778096, 2261)
        self.assertEqual((j.charge, j.mult), (1, 2))

    def called(self, line, data='orca5_freq.out', old='rks b3lyp sto-3g usesym freq'):
        """The sample output with another first line in its input."""
        text = gzip.open(os.path.join(DATA, data + '.gz'), 'rt', encoding='utf-8').read()
        self.assertIn(old, text)
        d = tempfile.mkdtemp()
        self.addCleanup(shutil.rmtree, d, ignore_errors=True)
        with open(os.path.join(d, 'a.out'), 'w', encoding='utf-8') as f:
            f.write(text.replace(old, line, 1).replace('utilizes the basis: STO-3G', 'utilizes the basis: def2-TZVP'))
        return qp.read_file(os.path.join(d, 'a.out'))[0]

    def test_methods_as_they_are_called(self):
        for line, name, rank in (
                ('RI-B2PLYP D3BJ def2-TZVP def2-TZVP/C', 'RI-B2PLYP', 3), ('RI-PWPB95 D3BJ def2-TZVP', 'RI-PWPB95', 3), ('DLPNO-B2PLYP def2-TZVP', 'DLPNO-B2PLYP', 3),
                ('DSD-PBEP86/2013 D3BJ def2-TZVP', 'DSD-PBEP86', 3), ('revDSD-PBEP86/2021 def2-TZVP', 'revDSD-PBEP86', 3), ('revPBE0 D3BJ def2-TZVP', 'revPBE0', 2),
                ('BHLYP def2-TZVP', 'BHandHLYP', 2), ('B97M-V def2-TZVP', 'B97M-V', 2), ('PW91 def2-SVP', 'PW91', 2), ('LC-BLYP def2-SVP', 'LC-BLYP', 2),
                ('RI-SCS-MP2 def2-TZVP', 'RI-SCS-MP2', 3), ('DLPNO-CCSD(T)-F12 cc-pVDZ-F12', 'DLPNO-CCSD(T)-F12', 5), ('DLPNO-CCSD(T1) def2-TZVP', 'DLPNO-CCSD(T1)', 5),
                ('XTB2', 'GFN2-xTB', 0), ('XTB', 'GFN2-xTB', 0), ('NEVPT2 def2-TZVP', 'NEVPT2', 4), ('CASSCF def2-TZVP', 'CASSCF', 2), ('r2SCAN0 def2-TZVP', 'r²SCAN0', 2)):
            j = self.called(line)
            self.assertEqual((j.name, qp.METHODS[j.key][1]), (name, rank), line)
            for k in qp.METHODS[j.key][2].split():
                self.assertIn(k, qp.REFS)

    def test_an_unknown_functional_is_not_called_hartree_fock(self):
        self.assertEqual(self.called('TightSCF RIJCOSX def2/J New24X def2-TZVP Grid5 CPCM(water) PAL8 Opt Freq').name, 'New24X')
        self.assertEqual(self.called('RKS def2-SVP TightSCF').name, 'DFT (B88 exchange, LYP correlation)')

    def test_hartree_fock_need_not_be_named(self):
        self.assertEqual(self.called('def2-SVP TightSCF', 'orca6_smd.log', 'HF NOCOSX NORI STO-3G TightSCF SP CPCM').name, 'HF')
        self.assertEqual(self.called('def2-SVP NewKeyword', 'orca6_smd.log', 'HF NOCOSX NORI STO-3G TightSCF SP CPCM').name, 'HF')


def orca(path, *jobs, **k):
    """Write a short output with the lines ORCA prints. A job is (input, name printed for its basis, basis functions, energy, atoms, other lines); compound: every part has an input of its own."""
    water = [('O', 0., 0., .1193), ('H', 0., .7632, -.4770), ('H', 0., -.7632, -.4770)]
    rule, compound = '=' * 80, k.get('compound')

    def echo(text):
        rows = text.split('\n') + ['                         ****END OF INPUT****']
        return [rule, ' ' * 39 + 'INPUT FILE', rule, 'NAME = input.inp'] + ['|%3d> %s' % (i + 1, row) for i, row in enumerate(rows)] + [rule, '']

    out = [' ' * 33 + '* O   R   C   A *', ' ' * 25 + 'Program Version 4.1.0 - RELEASE -', ''] + k.get('head', [])
    head = [['----- Orbital basis set information -----', 'Your calculation utilizes the basis: ' + job[1], ''] if job[1] else [] for job in jobs]
    out += sum(head, []) + echo('\n$new_job\n'.join(job[0] for job in jobs)) if not compound else []
    for i, job in enumerate(jobs):
        text, _, nbf, E, atoms, more = job + (None, ())[len(job) - 6:] if len(job) < 6 else job
        out += [' ' * 32 + 'COMPOUND JOB  %d ' % (i + 1)] + echo(text) + head[i] if compound else [' ' * 17 + '$$$$$$$$$$$$$$$$  JOB NUMBER  %d $$$$$$$$$$$$$$' % (i + 1)] * (len(jobs) > 1)
        out += ['-' * 33, 'CARTESIAN COORDINATES (ANGSTROEM)', '-' * 33] + ['  %-3s %11.6f %11.6f %11.6f' % a for a in atoms or water]
        out += ['', ' Hartree-Fock type      HFTyp           .... RHF', ' Total Charge           Charge          ....    0', ' Multiplicity           Mult            ....    1',
                ' Basis Dimension        Dim             ....  %d' % nbf] + list(more) + ['FINAL SINGLE POINT ENERGY    %18.12f' % E, '']
        out += [' ' * 20 + '***        THE OPTIMIZATION HAS CONVERGED     ***'] * ('opt' in text.lower())
    out.append(' ' * 29 + '****ORCA TERMINATED NORMALLY****')
    with open(path, 'w', encoding='utf-8') as f:
        f.write('\n'.join(out) + '\n')
    return path


class OtherOrcas(Folder):
    """Several jobs in one file, and what other versions of ORCA print."""

    def jobs(self, *jobs, **k):
        good, left = qp.read_jobs(orca(self.at('a.out'), *jobs, **k))
        self.assertEqual(left, [])
        return good

    def test_every_job_of_a_file_has_its_own_basis(self):
        """All names stand at the top, in the order of the jobs."""
        a, b, c = self.jobs(('!B3LYP Def2-SVP Opt', 'def2-SVP', 24, -76.3), ('!B3LYP Def2-TZVP Opt MORead\n%moinp "SVP.gbw"', 'def2-TZVP', 43, -76.4),
                            ('! PBE0 RIJCOSX\n%basis basis "cc-pVTZ" end', 'cc-pVTZ', 58, -76.5))
        self.assertEqual([(j.name, j.basis, j.nbf, float(j.E)) for j in (a, b, c)], [('B3LYP', 'def2-SVP', 24, -76.3), ('B3LYP', 'def2-TZVP', 43, -76.4), ('PBE0', 'cc-pVTZ', 58, -76.5)])
        self.assertEqual([j.route_src.text for j in (a, b, c)], ['|  1> !B3LYP Def2-SVP Opt', '|  3> !B3LYP Def2-TZVP Opt MORead', '|  6> ! PBE0 RIJCOSX'])

    def test_the_basis_as_it_was_asked_for(self):
        """Old versions leave the polarisation functions out of the name they print."""
        for line, printed, want in (('! B3LYP 6-31G* TightSCF', '6-31G', '6-31G(d)'), ('! B3LYP/G cc-pVDZ NormalPrint', 'cc-VDZ', 'cc-pVDZ'), ('! B3LYP\n%basis basis _3_21G\nend', '3-21G', '3-21G'),
                                    ('! BP86 RI ZORA-Def2-TZVP SARC/J ZORA', 'ZORA-def2-TZVP', 'ZORA-def2-TZVP'), ('! RI-MP2 def2-TZVP def2-TZVP/C', 'def2-TZVP', 'def2-TZVP'),
                                    ('! CCSD(T) aug-cc-pVTZ', 'aug-cc-pVTZ', 'aug-cc-pVTZ'), ('! HF pc-1', 'pc-1', 'pc-1'), ('! BP86 SVP', 'Ahlrichs-VDZ', 'SVP')):
            (j,) = self.jobs((line, printed, 24, -76.3))
            self.assertEqual(j.basis, want, line)

    def test_elements_with_another_basis(self):
        water = [('O', 0., 0., .1193), ('H', 0., .7632, -.4770), ('H', 0., -.7632, -.4770)]
        for text in ('! B3LYP def2-SVP\n%basis\n  newgto O "def2-TZVP" end\nend', '! B3LYP def2-SVP\n%basis NewGTO 8 "def2-TZVP" end end',
                     '! B3LYP def2-SVP\n* xyz 0 1\nO   0.0 0.0 0.1193 newgto "def2-TZVP" end\nH 0.0 0.7632 -0.4770\nH 0.0 -0.7632 -0.4770\n*'):
            (j,) = self.jobs((text, 'def2-SVP', 33, -76.3, water))
            self.assertEqual((j.basis, j.basis_by), ('def2-SVP/def2-TZVP(O)', [('def2-SVP', ['H']), ('def2-TZVP', ['O'])]), text)

    def test_the_solvent_belongs_to_one_job(self):
        head = ['Your calculation utilizes the SMD solvation module', '']
        smd = ['CPCM SOLVATION MODEL', '  Epsilon                                         ...      78.3550', 'Solvent:                                     ... WATER', 'SMD-CDS solvent descriptors:']
        a, b = self.jobs(('! B3LYP def2-SVP', 'def2-SVP', 24, -76.3), ('! B3LYP def2-SVP CPCM\n%cpcm smd true SMDsolvent "water" end', 'def2-SVP', 24, -76.31, None, smd), head=head)
        self.assertEqual((a.solvent, b.solvent.model, b.solvent.name), (None, 'SMD', 'water'))
        a, b = self.jobs(('! B3LYP def2-SVP CPCM(water)', 'def2-SVP', 24, -76.3, None, smd[:3]), ('! B3LYP def2-SVP CPCM\n%cpcm smd true SMDsolvent "water" end', 'def2-SVP', 24, -76.31, None, smd), head=head)
        self.assertEqual((a.solvent.model, b.solvent.model), ('CPCM', 'SMD'))

    def test_short_outputs(self):
        """With MINIPRINT charge and multiplicity only stand in the input."""
        for text in ('! PBE STO-3G MINIPRINT\n* xyz -1 2\nO 0 0 0\n*', '! PBE STO-3G MINIPRINT\n*xyzfile -1 2 a.xyz', '! PBE STO-3G MINIPRINT\n%coords\n CTyp xyz\n Charge -1\n Mult 2\nend'):
            path = orca(self.at('a.out'), (text, 'STO-3G', 7, -76.3))
            rows = [x for x in self.read('a.out').splitlines() if not x.startswith((' Total Charge', ' Multiplicity'))]
            with open(path, 'w', encoding='utf-8') as f:
                f.write('\n'.join(rows))
            (j,), left = qp.read_jobs(path)
            self.assertEqual((j.charge, j.mult, left), (-1, 2, []), text)
            self.assertIn(j.charge_src.line, (rows.index(x) + 1 for x in rows if re.search(r'(?i)xyz(file)? -1|charge -1', x)))

    def test_a_version_between_two_releases(self):
        self.jobs(('! PBE STO-3G', 'STO-3G', 7, -76.3))
        text = self.read('a.out').replace('Version 4.1.0 - RELEASE', 'Version 4.1.x - RELEASE')
        with open(self.at('a.out'), 'w', encoding='utf-8') as f:
            f.write(text)
        self.assertEqual(qp.read_jobs(self.at('a.out'))[0][0].version, '4.1')

    def test_functions_before_and_after_contraction(self):
        (j,) = self.jobs(('! B3LYP cc-pVDZ', 'cc-pVDZ', 976, -76.3, None, ['Number of basis functions                   ...   1300']))
        self.assertEqual(j.nbf, 976)

    def test_extrapolation_to_the_basis_set_limit(self):
        more = ['                     Extrapolated Energy 1 Basis=     cc-pVDZ', ' Basis Dimension        Dim             ....  213', '                     Extrapolated Energy 2 Basis=     cc-pVTZ',
                ' Basis Dimension        Dim             ....  486']
        (j,) = self.jobs(('!DLPNO-CCSD(T) Extrapolate(2/3,cc) RIJCOSX', 'cc-pVDZ', 213, -478.692700254507, None, more))
        self.assertEqual((j.name, j.basis, float(j.E)), ('DLPNO-CCSD(T)', 'CBS(cc-pVDZ/cc-pVTZ)', -478.692700254507))
        (j,) = self.jobs(('!DLPNO-CCSD(T) Extrapolate(3/4,def2)', 'def2-TZVPP', 213, -478.7))
        self.assertEqual(j.basis, 'CBS(3/4,def2)')

    def test_parts_of_a_compound_job(self):
        a, b = self.jobs(('! HF pc-1 TightOpt', 'pc-1', 47, -76.1), ('! PBE0 def2-TZVP', 'def2-TZVP', 43, -76.4), compound=True)
        self.assertEqual([(j.name, j.basis, float(j.E), j.opt) for j in (a, b)], [('HF', 'pc-1', -76.1, True), ('PBE0', 'def2-TZVP', -76.4, False)])

    def test_atoms_that_are_none(self):
        """Dummies, ghosts and the potentials around an embedded cluster."""
        water = [('O', 0., 0., .1193), ('H', 0., .7632, -.4770), ('H', 0., -.7632, -.4770)]
        for more in ([('-', 1., 0., 0.), ('-', 0., 1., 0.)], [('Ca>', -3.12, 3.215, 6.3)], [('O :', 3., 0., 0.), ('H :', 3.5, .7, 0.)], [('O:', 3., 0., 0.)], [('Q', 3., 0., 0.)]):
            (j,) = self.jobs(('! HF STO-3G', 'STO-3G', 7, -74.9, more[:1] + water + more[1:]))
            self.assertEqual((j.formula, len(j.atoms)), ('H2O', 3), more)

    def test_the_damping_of_d3(self):
        """The word D3 leaves it to the version of ORCA; the output says which it was."""
        for word, printed, head, want in (('D3', 'Becke-Johnson', 'with the Becke-Johnson damping scheme (D3BJ)', 'D3(BJ)'), ('D3', 'zero', 'with the zero-damping scheme (D30)', 'D3'),
                                          ('D3BJ', 'Becke-Johnson', 'with the Becke-Johnson damping scheme (D3BJ)', 'D3(BJ)'), ('D3ZERO', 'zero', 'with the zero-damping scheme (D30)', 'D3')):
            for more, top in (([' ' * 26 + 'USING %s damping   ' % printed], []), ([], ['Your calculation utilizes the atom-pairwise dispersion correction', head])):
                (j,) = self.jobs(('! B3LYP def2-SVP ' + word, 'def2-SVP', 24, -76.3, None, more), head=top)
                self.assertEqual((j.name, j.disp), ('B3LYP', want), word)

    def test_excited_states_without_a_functional(self):
        good, left = qp.read_jobs(orca(self.at('a.out'), ('! RHF ZINDO/S\n%cis\n nroots 25\nend', 'def2-SVP', 24, -76.3)))
        self.assertEqual((good, [x.why for x in left]), ([], ['excited-state job']))


class NWChem(Case):
    def test_frequency_job(self):
        j = job('nwchem7_freq.out')
        self.assertEqual((j.program, j.version), ('NWChem', '7.0.2'))
        self.assertEqual((j.method, j.basis, j.nbf), ('B3LYP', 'STO-3G', 60))
        self.val(j.E, -382.308240734642, 548)
        self.val(j.ZPE, 0.177031, 2748)
        self.val(j.dH, 0.186853, 2750)
        self.val(j.S, 91.890, 2752)
        self.val(j.T, 298.15, 2745)
        self.assertEqual((len(j.freqs), len(j.ir), j.nimag), (54, 54, 0))
        self.assertAlmostEqual(j.freqs[0], 49.010, places=2)
        self.val(j.homo, -0.1529966, 877)
        self.val(j.lumo, 0.03750916, 887)

    def test_gibbs_energy_is_worked_out_from_printed_terms(self):
        j = job('nwchem7_freq.out')
        want = -382.308240734642 + 0.186853 - 298.15 * 91.890 / 1000 / 627.5094740631
        self.assertAlmostEqual(j.G, want, places=9)
        self.assertIsNone(j.G.src)
        self.assertEqual([p.src.line for p in j.G.parts], [548, 2750, 2745, 2752])

    def test_optimisation(self):
        j = job('nwchem7_opt.out')
        self.val(j.E, -382.308261640255, 5340)
        self.assertEqual((j.opt, j.converged, len(j.steps)), (True, True, 4))

    def test_correlated_and_dispersion(self):
        j = job('nwchem7_ccsdt.out')
        self.val(j.E, -75.017834858913247, 631)
        self.assertEqual(j.method, 'CCSD(T)')
        self.assertEqual((job('nwchem7_d3.out').method, job('nwchem7_d3.out').disp), ('BP86', 'D3'))


def nwchem(path, deck, *jobs):
    """Write a short output with the lines NWChem prints. A job is (lines before the energy, word in front of the energy, energy); atoms in a geometry are (tag, charge, x, y, z)."""
    out = [' argument  1 = a.nw', '', '', '============================== echo of input deck ==============================', deck, '=' * 80, '',
           '              Northwest Computational Chemistry Package (NWChem) 7.0.2', '']
    for lines, word, E in jobs:
        out += [' ' * 32 + 'NWChem Input Module', ' ' * 32 + '-------------------', ''] + lines + ['', '         %s = %20.12f' % (word, E), '', ' Task  times  cpu:        1.0s     wall:        1.0s', '']
    with open(path, 'w', encoding='utf-8') as f:
        f.write('\n'.join(out) + '\n')
    return path


def nwchem_shape(atoms, name='geometry'):
    return [' ' * 32 + 'Geometry "%s" -> ""' % name, '', ' Output coordinates in angstroms (scale by  1.889725989 to convert to a.u.)', '', '  No.       Tag          Charge          X              Y              Z',
            ' ---- ---------------- ---------- -------------- -------------- --------------'] + \
        ['%5d %-16s %10.4f %14.8f %14.8f %14.8f' % ((k + 1,) + tuple(a)) for k, a in enumerate(atoms)] + ['']


class OtherNWChems(Folder):
    WATER = [('O', 8, 0., 0., .1193), ('H', 1, 0., .7632, -.4770), ('H', 1, 0., -.7632, -.4770)]
    BASIS = [' Summary of "ao basis" -> "ao basis" (cartesian)', ' ' + '-' * 78, '       Tag                 Description            Shells   Functions and Types',
             ' ---------------- ------------------------------  ------  ---------------------', ' O                          6-31g                    5        9   3s2p', ' H                          6-31g                    2        2   2s', '', '']

    def jobs(self, deck, *jobs):
        good, left = qp.read_jobs(nwchem(self.at('a.out'), deck, *jobs))
        self.assertEqual(left, [])
        return good

    def test_names_of_functionals(self):
        exact = '                     Hartree-Fock (Exact) Exchange  1.000          '
        for xc, rows, want in (('xc hfexch', [exact], 'HF'), ('xc HFexch', [exact], 'HF'),
                               ('', ['                        Slater Exchange Functional  1.000 local    ', '                      VWN V Correlation Functional  1.000 local    '], 'SVWN'),
                               ('xc mpw91', ['                        mPW91  Exchange Functional  1.000          '], 'mpw91')):
            (j,) = self.jobs('dft\n %s\nend\ntask dft' % xc, (nwchem_shape(self.WATER) + self.BASIS + ['              XC Information', '              --------------'] + rows, 'Total DFT energy', -76.))
            self.assertEqual((j.name, j.formula, float(j.E)), (want, 'H2O', -76.), xc)

    def test_multiplicity_of_hartree_fock_jobs(self):
        for rows, charge, mult in ((['  closed shells   =     5', '  open shells     =     0', '  charge          =   0.00'], 0, 1), (['  closed shells   =     4', '  open shells     =     1', '  charge          =   1.00'], 1, 2),
                                   (['  alpha electrons =     6', '  beta  electrons =     4', '  charge          =   0.00', '  wavefunction    = UHF '], 0, 3)):
            (j,) = self.jobs('task scf', (nwchem_shape(self.WATER) + self.BASIS + ['                                 NWChem SCF Module', '  functions       =    13'] + rows, 'Total SCF energy', -76.))
            self.assertEqual((j.name, j.charge, j.mult, j.nbf), ('HF', charge, mult, 13))

    def test_names_of_solvents(self):
        """The output knows the name even if the input has a short one or none."""
        for block, printed, eps, want in (('do_cosmo_smd true\n solvent h2o', ('h2o', 'water'), 78.4, ('SMD', 'water')), ('do_cosmo_smd true', ('h2o', 'water'), 78.4, ('SMD', 'water')),
                                          ('do_cosmo_smd true\n solvent dmso', ('dmso', 'dimethylsulfoxide'), 46.8, ('SMD', 'dimethylsulfoxide')), ('dielec 78.4', ('unkn', 'unknown'), 78.4, ('COSMO', '')),
                                          ('dielec 4.0', ('h2o', 'water'), 4., ('COSMO', '')), ('', ('h2o', 'water'), 78.4, ('COSMO', 'water'))):
            rows = [' solvent parameters', ' solvname_short: %-8s' % printed[0], ' solvname_long:  %-35s' % printed[1], '          -cosmo- solvent', ' dielectric constant -eps-     =  %.2f' % eps, ' COSMO solvation results']
            (j,) = self.jobs('cosmo\n %s\nend\ntask scf' % block, (nwchem_shape(self.WATER) + self.BASIS + rows, 'Total SCF energy', -76.))
            self.assertEqual((j.solvent.model, j.solvent.name, j.solvent.eps), want + (eps,), block)

    def test_geometry_in_atomic_units(self):
        rows = nwchem_shape([(t, z) + tuple(v / .529177210903 for v in (x, y, w)) for t, z, x, y, w in self.WATER])
        (j,) = self.jobs('task scf', ([x.replace('in angstroms (scale by  1.889725989', 'in a.u. (scale by  1.000000000') for x in rows] + self.BASIS, 'Total SCF energy', -76.))
        self.assertEqual(j.formula, 'H2O')
        self.assertAlmostEqual(j.atoms[1][2], .7632, places=6)

    def test_ghost_atoms(self):
        basis = self.BASIS[:-2] + [' bqO                        aug-cc-pvdz              9       23   4s3p2d', '', '']
        (j,) = self.jobs('task scf', (nwchem_shape(self.WATER + [('bqO', 0, 3., 0., 0.), ('XH', 0, 3., .7, 0.)]) + basis, 'Total SCF energy', -76.))
        self.assertEqual((j.formula, len(j.atoms), j.basis), ('H2O', 3, '6-31G'))

    def test_every_task_with_the_geometry_that_was_set_for_it(self):
        """All geometries of an input may be printed at once, before the first task."""
        far = [(t, z, x + 5, y, w) for t, z, x, y, w in self.WATER]
        shapes = nwchem_shape(self.WATER + far, 'both') + nwchem_shape(self.WATER, 'one')
        both, one = self.jobs('geometry both\nend\ngeometry one\nend\nset geometry both\ntask scf\nset geometry one\ntask scf', (shapes + self.BASIS, 'Total SCF energy', -152.), (self.BASIS, 'Total SCF energy', -76.))
        self.assertEqual([(j.formula, float(j.E)) for j in (both, one)], [('H4O2', -152.), ('H2O', -76.)])


class Psi4(Case):
    def test_frequency_job_uses_the_undisplaced_energy(self):
        j = job('psi4_freq.out')
        self.assertEqual((j.program, j.version), ('Psi4', '1.7'))
        self.assertEqual((j.method, j.basis, j.nbf), ('B3LYP', 'STO-3G', 60))
        self.val(j.E, -382.31091156, 42207)
        self.val(j.ZPE, 0.17709102, 42214)
        self.val(j.H, -382.12398393, 42231)
        self.val(j.G, -382.16773449, 42239)
        self.assertEqual((len(j.freqs), len(j.ir), j.nimag, len(j.atoms)), (54, 54, 0, 20))
        self.val(j.freqs[0], 46.6838, 41621)
        self.assertAlmostEqual(max(abs(a[1]) for a in j.atoms), 4.93, places=1)   # bohr turned into angstrom

    def test_optimisation(self):
        j = job('psi4_opt.out')
        self.val(j.E, -382.3082488195958035, 1826)
        self.assertEqual((j.opt, j.converged, len(j.steps)), (True, True, 3))
        self.assertEqual(j.formula, 'C10H10')               # the last geometry is printed without a table header

    def test_correlated_and_dispersion(self):
        self.val(job('psi4_ccsdt.out').E, -75.017834880709472, 482)
        self.assertEqual((job('psi4_d3.out').method, job('psi4_d3.out').disp), ('BP86', 'D3'))


class OtherPsi4s(Folder):
    """What version 1.0 prints in another way."""

    def old(self, name, *pairs):
        with gzip.open(os.path.join(DATA, name + '.gz'), 'rt', encoding='utf-8') as f:
            text = f.read()
        for old, new in ((r'Psi4 1\.7 release', 'Psi4 1.0.54 Driver'), (r'=> Composite Functional: (\S+) <=', r'=> \1 Composite Functional <='),
                         (r'\*\*\* Psi4 exiting', '*** PSI4 exiting')) + pairs:
            text, n = re.subn(old, new, text)
            self.assertTrue(n, old)
        with open(self.at('a.out'), 'w', encoding='utf-8') as f:
            f.write(text)
        good, left = qp.read_jobs(self.at('a.out'))
        self.assertEqual(left, [])
        return good

    def test_functional_and_basis(self):
        (j,) = self.old('psi4_opt.out')
        self.assertEqual((j.version, j.name, j.basis, j.nbf, j.opt, j.converged), ('1.0.54', 'B3LYP', 'STO-3G', 60, True, True))
        self.assertAlmostEqual(j.E, -382.3082488195958035)
        self.assertIn('B3LYP Composite Functional', j.level_src.text)

    def test_basis_as_version_0_5_prints_it(self):
        rows = ['  -AO BASIS SET INFORMATION:', '    Name                   = STO-3G', '    Total number of shells = 40', '    Number of primitives   = 120', '    Number of AO           = 60', '    Number of SO           = 60', '']
        (j,) = self.old('psi4_opt.out', (r'(?m)(==> Primary Basis <==\n\n)(?:.+\n)+', r'\1' + '\n'.join(rows)))
        self.assertEqual((j.basis, j.nbf), ('STO-3G', 60))

    def test_an_auxiliary_basis_is_not_the_basis(self):
        """It comes later and has no name, or one without brackets."""
        for name in ('', 'CC-PVDZ-JKFIT'):
            (j,) = self.old('psi4_d3.out', (r'  Basis Set: \(.*', '  Basis Set: ' + name))
            self.assertEqual((j.name, j.basis, j.nbf), ('BP86', 'STO-3G', 60))

    def test_table_of_frequencies(self):
        """One line for every mode, an imaginary one with an i behind it, and no intensities."""
        with gzip.open(os.path.join(DATA, 'psi4_freq.out.gz'), 'rt', encoding='utf-8') as f:
            modes = re.findall(r'(\d+\.\d+)(i?)', ''.join(re.findall(r'Freq \[cm\^-1\](.*)', f.read())))
        table = '\n\t  Irrep      Harmonic Frequency   \n\t                  (cm-1)          \n\t-----------------------------------------------\n' + \
            ''.join('\t     Ag      %11.4f%s  \n' % (float(x), 'i' if k == 0 else '') for k, (x, _) in enumerate(modes)) + '\t-----------------------------------------------\n'
        (j,) = self.old('psi4_freq.out', (r'(?m)^  (Freq \[cm|IR activ \[).*\n', ''), (r'(?m)^(?=  ==> Thermochemistry Components)', table))
        self.assertEqual((j.freq, len(j.freqs), j.nimag, j.ir), (True, 54, 1, []))
        self.assertAlmostEqual(j.freqs[0], -46.6838)
        self.assertAlmostEqual(j.G, -382.16773449)

    def test_several_molecules_in_one_input(self):
        """A loop over molecules at one level writes one energy after the other; none of them may be lost."""
        with gzip.open(os.path.join(DATA, 'psi4_d3.out.gz'), 'rt', encoding='utf-8') as f:
            text = f.read()
        a, z = text.index('*** tstart() called'), text.index('*** Psi4 exiting')
        run, E = text[a:z], '-382.3274'
        self.assertGreater(run.count(E), 1)
        moved = re.sub(r'(?m)^(    +H +)(-?\d+)(\.\d+ .*)$', lambda m: '%s%d%s' % (m.group(1), int(m.group(2)) + 1, m.group(3)), run).replace(E, '-382.2000')
        other = run.replace('charge = 0, multiplicity = 1', 'charge = 1, multiplicity = 2').replace(E, '-382.1000')
        with open(self.at('a.out'), 'w', encoding='utf-8') as f:
            f.write(text[:a] + run + run + moved + other + text[z:])
        good, left = qp.read_jobs(self.at('a.out'))
        self.assertEqual(([(round(float(j.E), 3), j.charge, j.name) for j in good], left), ([(-382.327, 0, 'BP86'), (-382.2, 0, 'BP86'), (-382.1, 1, 'BP86')], []))
        self.assertEqual([j.place[-2:] for j in good], ['#1', '#2', '#3'])

    def test_ghost_atoms(self):
        """A fragment in the basis of the complex: 'Gh(H)' is no atom."""
        with gzip.open(os.path.join(DATA, 'psi4_d3.out.gz'), 'rt', encoding='utf-8') as f:
            text = f.read()
        n = len(re.findall(r'(?m)^    +H +-?\d+\.\d+ ', text))
        with open(self.at('a.out'), 'w', encoding='utf-8') as f:
            f.write(re.sub(r'(?m)^    ( +)H( +-?\d+\.\d+ )', r'\1Gh(H)\2', text))
        good, left = qp.read_jobs(self.at('a.out'))
        self.assertGreater(n, 5)
        self.assertEqual(([j.formula for j in good], left), (['C10'], []))

    def test_two_optimisations_in_one_input(self):
        with gzip.open(os.path.join(DATA, 'psi4_opt.out.gz'), 'rt', encoding='utf-8') as f:
            text = f.read()
        a, z = text.index('*** tstart() called'), text.index('*** Psi4 exiting')
        run = text[a:z]
        moved = re.sub(r'(?m)^(    +H +)(-?\d+)(\.\d+ .*)$', lambda m: '%s%d%s' % (m.group(1), int(m.group(2)) + 1, m.group(3)), run).replace('-382.30', '-382.20')
        with open(self.at('a.out'), 'w', encoding='utf-8') as f:
            f.write(text[:a] + run + moved + text[z:])
        good, left = qp.read_jobs(self.at('a.out'))
        self.assertEqual(([(round(float(j.E), 3), j.opt, j.converged, len(j.steps)) for j in good], left), ([(-382.308, True, True, 3), (-382.208, True, True, 3)], []))

    def test_what_came_before_version_1_is_named(self):
        with open(self.at('a.out'), 'w') as f:
            f.write('    ----\n          PSI4: An Open-Source Ab Initio Electronic Structure Package\n                              PSI 4.0.0-beta5 Driver\n')
        good, left = qp.read_jobs(self.at('a.out'))
        self.assertEqual(good, [])
        self.assertIn('Psi4 beta', left[0].why)


class Others(Folder):
    def test_xtb(self):
        j = job('xtb_freq.out')
        self.assertEqual((j.program, j.version, j.method), ('xTB', '6.6.1', 'GFN2-xTB'))
        self.val(j.E, -26.438242468338, 435)
        self.val(j.H, -26.266467652754, 436)
        self.val(j.G, -26.310999637373, 437)
        self.val(j.ZPE, 0.161236858990, 429)
        self.assertEqual((len(j.freqs), len(j.ir), j.nimag), (54, 54, 0))
        self.assertEqual((job('xtb_opt.out').opt, job('xtb_opt.out').converged), (True, True))
        self.assertEqual(job('xtb_opt.out').formula, 'C10H10')

    def test_xtb_structures_in_the_format_of_the_input(self):
        """xtb writes the last geometry as it got the first one: xyz, SDF or the format of Turbomole, which is in bohr."""
        with gzip.open(os.path.join(DATA, 'xtb_opt.out.gz'), 'rt', encoding='utf-8') as f:
            text = f.read()
        want = job('xtb_opt.out').atoms
        rows = {'sdf': [' xtb: 6.7.1pre (5071a88)', '          04192610023D', '', ' 20 20  0     0  0            999 V2000'] + ['%10.4f%10.4f%10.4f %-3s 0  0  0  0  0  0  0  0  0  0  0  0' % (x, y, z, e) for e, x, y, z in want] + ['  1  2  1  0  0  0  0', 'M  END', '$$$$', ''],
                'coord': ['$coord'] + ['%22.14f%22.14f%22.14f      %s' % tuple([v / .529177210903 for v in (x, y, z)] + [e.lower()]) for e, x, y, z in want] + ['$end', '']}
        for name, lines in rows.items():
            new, n = re.subn(r'( final structure:\n=+\n)(.+\n)+', lambda m: m.group(1) + '\n'.join(lines) + '\n', text)
            with open(self.at(name + '.out'), 'w', encoding='utf-8') as f:
                f.write(new)
            good, left = qp.read_jobs(self.at(name + '.out'))
            self.assertEqual((n, [(j.formula, len(j.atoms)) for j in good], left), (1, [('C10H10', 20)], []), name)
            self.assertLess(max(abs(p - q) for a, b in zip(good[0].atoms, want) for p, q in zip(a[1:], b[1:])), 1e-4)

    def test_quick(self):
        j = job('quick_opt.out')
        self.assertEqual((j.program, j.method, j.basis), ('QUICK', 'PBE0', 'def2-SVP'))
        self.val(j.E, -474.173117628, 539)
        self.assertEqual((j.opt, j.converged, len(j.steps), j.formula), (True, False, 4, 'H2OS'))
        with gzip.open(os.path.join(DATA, 'quick_opt.out.gz'), 'rt', encoding='utf-8') as f:         # the version in AmberTools 22 has another banner
            text = f.read().replace('K.M.\n  QUICK-23.08', 'K.M. QUICK-22.03\n ').replace('https://github.com/merzlab/QUICK.', 'quick@example.org')
        with open(self.at('old.out'), 'w', encoding='utf-8') as f:
            f.write(text)
        old = qp.read_file(self.at('old.out'))[0]
        self.assertEqual((old.program, old.version, old.E, old.formula), ('QUICK', '22.03', j.E, 'H2OS'))


def chain(turn):
    """Four carbons with the dihedral angle given (degrees), and two hydrogens that make the ends differ."""
    t = math.radians(turn)
    c = [(6, -.55, 1.42, 0.), (6, 0., 0., 0.), (6, 1.53, 0., 0.), (6, 2.08, 1.42 * math.cos(t), 1.42 * math.sin(t))]
    h = [(1, -1.64, 1.40, 0.), (1, 3.17, 1.40 * math.cos(t), 1.40 * math.sin(t))]
    return c + h


def mirror(atoms):
    return [(z, x, y, -w) for z, x, y, w in atoms]


def stretch(atoms, d):
    return [(z, x, y, w * (1 + d)) for z, x, y, w in atoms]


class Scan(Folder):
    def project(self, **k):
        return qp.load(dict({'folder': self.dir}, **k))

    def reasons(self, p):
        return {os.path.relpath(x.file, self.dir): x.why for x in p.left}

    def test_every_file_is_accounted_for(self):
        gau(self.at('a.log'), -76.40)
        gau(self.at('b.log'), -76.41, atoms=stretch(WATER, .1))
        gau(self.at('dead.log'), -76.42, end=False)
        for name, text in (('a.gjf', '# b3lyp'), ('notes.txt', 'x'), ('empty.log', ''), ('g98.out', ' Entering Gaussian System\n generated by the xtb code\n')):
            with open(self.at(name), 'w', encoding='utf-8') as f:
                f.write(text)
        with open(self.at('plot.png'), 'wb') as f:
            f.write(bytes(range(256)) * 20)
        p = self.project()
        self.assertEqual((p.used, len(p.left), p.other), (2, 1, 5))

    def test_crash_is_quoted_with_its_line(self):
        path = gau(self.at('a.log'), -76.4, end=False)
        with open(path, 'a', encoding='utf-8') as f:
            f.write(' Error termination via Lnk1e in /g16/l502.exe at Mon Jan  1 00:00:00 2024.\n')
        gau(self.at('b.log'), -76.41)
        left = self.project().left[0]
        self.assertEqual(left.why, 'ended with an error')
        self.assertIn('l502.exe', left.src.text)
        with open(path, encoding='utf-8') as f:
            self.assertEqual(left.src.line, len(f.readlines()))

    def test_unfinished_and_unconverged(self):
        gau(self.at('ok.log'), -76.4)
        gau(self.at('cut.log'), -76.41, end=False)
        path = gau(self.at('opt.log'), -76.42, '# opt b3lyp/6-31g(d)')
        with open(path, encoding='utf-8') as f:
            text = f.read().replace(' Optimization completed.', ' Optimization stopped.')
        with open(path, 'w', encoding='utf-8') as f:
            f.write(text)
        self.assertEqual(self.reasons(self.project()), {'cut.log': 'stops before the end of the calculation',
                                                        'opt.log': 'the optimisation did not converge'})

    def test_scans_and_unknown_programs_are_named(self):
        gau(self.at('ok.log'), -76.4)
        gau(self.at('irc.log'), -76.4, '# irc=calcfc b3lyp/6-31g(d)')
        with open(self.at('q.out'), 'w', encoding='utf-8') as f:
            f.write('                  Welcome to Q-Chem\n')
        self.assertEqual(self.reasons(self.project()), {'irc.log': 'IRC path', 'q.out': 'Q-Chem output, which is not supported'})

    def test_rigid_scan_of_orca(self):
        with gzip.open(os.path.join(DATA, 'orca5_d3.out.gz'), 'rt', encoding='utf-8') as f:
            text = f.read()
        with open(self.at('point.out'), 'w', encoding='utf-8') as f:
            f.write(text)
        with open(self.at('turn.out'), 'w', encoding='utf-8') as f:
            f.write(text.replace('****END OF INPUT****', '****END OF INPUT****\n%s\n* Parameter Scan Calculation *\n' % ('=' * 80)))
        self.assertEqual(self.reasons(self.project()), {'turn.out': 'scan'})

    def change(self, path, *pairs):
        with open(path, encoding='utf-8') as f:
            text = f.read()
        for old, new in pairs:
            self.assertIn(old, text)
            text = text.replace(old, new)
        with open(path, 'w', encoding='utf-8') as f:
            f.write(text)

    def test_energy_with_an_exponent(self):
        self.change(gau(self.at('a.log'), -.05, atoms=[(1, 0, 0, 0)], mult=2), ('-0.0500000000', '-0.500000000000D-01'))
        self.assertEqual(qp.read_file(self.at('a.log'))[0].E, -.05)

    def test_numbers_and_elements_that_cannot_be(self):
        gau(self.at('ok.log'), -76.4)
        self.change(gau(self.at('modes.log'), -76.4, '# freq b3lyp/6-31g(d)', freqs=(1600., 3600., 3700.)), ('3600.0000', '3.0D+999'))
        shutil.copy(os.path.join(DATA, 'xtb_freq.out.gz'), self.at('xtb.out.gz'))
        with open(self.at('dvb_ir.xyz'), 'w', encoding='utf-8') as f:
            f.write('1\n\nEne 0.0 0.0 0.0\n')
        self.change(gau(self.at('cold.log'), -76.4, '# freq b3lyp/6-31g(d)', WATER, (1600., 3600., 3700.), .02, .024, .003), (' Temperature   298.150 Kelvin.', ''))
        p = self.project()
        self.assertEqual(p.used, 1)
        self.assertEqual(self.reasons(p), {'modes.log': 'could not be read (a number is too large)',
                                           'xtb.out.gz': 'could not be read (there is no element Ene)', 'cold.log': 'could not be read (the temperature is missing)'})

    def test_xtb_takes_the_structure_from_the_file_next_to_it(self):
        shutil.copy(os.path.join(DATA, 'xtb_freq.out.gz'), self.at('a.out.gz'))
        with open(self.at('dvb_ir.xyz'), 'wb') as f:
            f.write(b'3\nin \xc5\nO 0.0 0.0 0.0\nH 0.0 0.76 -0.59\nH 0.0 -0.76 -0.59\n')     # a sign that is not UTF-8
        self.assertEqual(qp.read_file(self.at('a.out.gz'))[0].formula, 'H2O')

    def test_one_broken_file_does_not_stop_the_rest(self):
        gau(self.at('ok.log'), -76.4)
        path = gau(self.at('bad.log'), -76.4)
        with open(path, encoding='utf-8') as f:
            text = f.read().replace(' Zero', '').replace('      1          8           0        0.000000', '      1          8           0        ********')
        with open(path, 'w', encoding='utf-8') as f:
            f.write(text)
        p = self.project()
        self.assertEqual(p.used, 1)
        self.assertIn('could not be read', p.left[0].why)

    def test_brackets_and_patterns_in_paths(self):
        for name, E in (('a.log', -76.40), ('b.log', -76.41), ('old.log', -76.42)):
            gau(self.at('water [2]', 'sub', name), E, atoms=stretch(WATER, -10 * E - 764))
        root = self.at('water [2]')
        for spec, used in (({'folder': root, 'exclude': 'sub/old.*'}, 2), ({'folder': root, 'files': ['sub/[ab].log']}, 3),
                           ({'files': [os.path.join(root, 'sub', 'a.log')]}, 1), ({'files': [os.path.join('water [2]', 'sub', '?.log')]}, 2),
                           ({'states': [{'label': 'R', 'files': 'water [2]/sub/a.log'}, {'label': 'P', 'files': 'water [2]/sub/b.*'}]}, 2)):
            with self.subTest(spec=spec), open(self.at('in.json'), 'w', encoding='utf-8') as f:
                f.write(json.dumps(spec))
                f.flush()
                self.assertEqual(qp.load(self.at('in.json')).used, used)

    @unittest.skipIf(os.name == 'nt', 'links need extra rights there')
    def test_links_and_things_that_cannot_be_opened(self):
        gau(self.at('data', 'R', 'r.log'), -76.40)
        gau(self.at('far', 'P', 'p.log'), -76.41, atoms=stretch(WATER, .1))
        os.symlink(self.at('far', 'P'), self.at('data', 'P'))
        os.symlink(self.at('data'), self.at('data', 'round'))
        os.symlink(self.at('gone.log'), self.at('data', 'dead.log'))
        os.mkfifo(self.at('data', 'pipe'))
        p = qp.load({'folder': self.at('data')})
        self.assertEqual([s.label for s in p.sets[0].states], ['R', 'P'])
        self.assertEqual([(os.path.basename(x.file), x.why) for x in p.left], [('dead.log', 'cannot be opened (No such file or directory)')])

    def test_own_output_is_skipped(self):
        """Also if the paper was written into the folder of the calculations."""
        gau(self.at('a', 'one.log'), -158., atoms=chain(180)), gau(self.at('b', 'two.log'), -158.001, atoms=chain(60))
        for folder in ('a', 'b', 'a/b_paper'):
            qp.run(self.at('b'), output=self.at(*folder.split('/')), formats=PLAIN)
        for _ in range(2):
            p = self.project()
            self.assertEqual((p.used, p.other, p.left, len(p.sets[0].states)), (2, 0, [], 2))
            qp.run(self.at('a'), output=self.at('a'), formats=PLAIN)

    def test_a_folder_that_cannot_be_opened_is_named(self):
        gau(self.at('ok.log'), -76.4), gau(self.at('old', 'x.log'), -76.5)
        real = os.scandir

        def closed(path='.'):
            if str(path).endswith('old'):
                raise PermissionError(13, 'Permission denied', path)
            return real(path)

        with unittest.mock.patch.object(os, 'scandir', closed):
            p = self.project()
        self.assertEqual(self.reasons(p), {'old': 'cannot be opened (Permission denied)'})
        self.assertIn('old', qp.compose(p).text())


class States(Folder):
    def states(self, **k):
        return [[s.label for s in x.states] for x in qp.load(dict({'folder': self.dir}, **k)).sets]

    def test_same_structure_is_one_state_whatever_the_files_are_called(self):
        gau(self.at('anti', 'opt.log'), -158.1, '# opt b3lyp/6-31g(d)', chain(180))
        gau(self.at('anti', 'freq.log'), -158.1, '# freq b3lyp/6-31g(d)', chain(180), ZPE=.13, dH=.14, dG=.10)
        gau(self.at('single_points', 'x17.log'), -158.3, '# b3lyp/def2tzvp', turned(chain(180)), nbf=99)
        gau(self.at('gauche', 'opt.log'), -158.0, '# opt b3lyp/6-31g(d)', chain(60))
        gau(self.at('gauche', 'freq.log'), -158.0, '# freq b3lyp/6-31g(d)', chain(60), ZPE=.13, dH=.14, dG=.10)
        gau(self.at('single_points', 'x18.log'), -158.2, '# b3lyp/def2tzvp', turned(chain(60)), nbf=99)
        p = qp.load({'folder': self.dir})
        self.assertEqual([(s.label, len(s.jobs)) for s in p.sets[0].states], [('anti', 3), ('gauche', 3)])

    def test_names_from_files_in_one_folder(self):
        for n, (name, turn) in enumerate((('R', 180), ('TS1', 120), ('P', 60))):
            gau(self.at(name + '_opt.log'), -158 - n, '# opt b3lyp/6-31g(d)', chain(turn))
            gau(self.at(name + '_freq.log'), -158 - n, '# freq b3lyp/6-31g(d)', chain(turn), ZPE=.13, dH=.14, dG=.10)
        self.assertEqual(self.states(), [['R', 'TS1', 'P']])

    def test_a_word_for_the_kind_of_job_can_be_the_name(self):
        for n, name in enumerate(('start', 'TS', 'final')):
            gau(self.at(name + '.log'), -158 - n, atoms=chain(20 + 13 * n))
        self.assertEqual(self.states(), [['start', 'TS', 'final']])

    def test_level_in_the_file_name_is_not_part_of_the_name(self):
        for name, turn in (('c1', 180), ('c2', 60)):
            gau(self.at('b3lyp-631gd_' + name + '_opt.log'), -158., '# opt b3lyp/6-31g(d)', chain(turn))
            gau(self.at(name + '_m062x_def2tzvp_sp.log'), -158.5, '# m062x/def2tzvp', chain(turn), nbf=99)
        self.assertEqual(self.states(), [['c1', 'c2']])

    def test_order_along_a_reaction(self):
        names = ['P', 'TS3', 'IM2b', 'TS2b', 'IM1b', 'R', 'TS2a', 'TS1', 'IM1a', 'IM2a', 'IM10', 'TS10']
        for n, name in enumerate(names):
            gau(self.at(name, 'x.log'), -158 - n / 1e3 + .05 * ('TS' in name), atoms=chain(20 + 13 * n))
        self.assertEqual(self.states(), [['R', 'TS1', 'IM1a', 'IM1b', 'TS2a', 'IM2a', 'TS2b', 'IM2b', 'TS3', 'TS10', 'IM10', 'P']])

    def test_a_path_neither_starts_nor_ends_with_a_transition_state(self):
        for k, names in enumerate(('R TS1 IM TS2 P', 'R IM1 TS IM2 P', 'R IM1 TS1 IM2 P', 'IM1 TS1 IM2 TS2 P', 'R TS1 IM1 TS2 IM2', 'R TS1 INT1 TS2 INT2 TS3 P', 'TS IM')):
            for n, name in enumerate(names.split()):
                gau(self.at(str(k), name + '.log'), -158 - n / 1e3 + .05 * ('TS' in name), atoms=chain(20 + 13 * n))
            want = names.split() if names != 'TS IM' else ['IM', 'TS']
            self.assertEqual([s.label for s in qp.load(self.at(str(k))).sets[0].states], want)

    def test_a_transition_state_lies_above_its_neighbours(self):
        for names, energies in (('R TS1 IM1 TS2 IM2 IM3', (0, 1, 2, 13.5, 11.8, 15.7)), ('R IM1 TS1 IM2 TS2 IM3', (0, 2, 9, 3, 13.5, 11.8)),
                                ('R TS1 IM1 TS2 IM2 P', (0, 12, 10.5, 13.5, 3, -7)), ('R TS1 IM1a IM1b TS2a IM2a TS2b IM2b TS3 IM3 P', (0, 16.6, 15.2, 11.2, 11.8, 12.7, 11.6, 7.4, 7, 6.8, -2.9))):
            folder = self.at(names.replace(' ', ''))
            for n, (name, E) in enumerate(zip(names.split(), energies)):
                gau(os.path.join(folder, name + '.log'), -158 + E / 627.5, atoms=chain(20 + 13 * n))
            self.assertEqual([s.label for s in qp.load(folder).sets[0].states], names.split())

    def test_usual_ways_to_name_files_give_the_order_of_the_path(self):
        for k, names in enumerate((
                'R TS-1 IM-1 TS-2 P', 'R TS_1 IM_1 TS_2 P', 'r ts01 im01 ts02 p', 'Reactant Intermediate1 TS1 Intermediate2 Product', 'SM RC TS PC P',
                'reactant_complex TS product_complex', 'ReactantComplex TS ProductComplex', 'A TS-AB B TS-BC C', '1 1-ts 2 2-ts 3', '1 TS1-2 2 TS2-3 3',
                '1 TS12 2 TS23 3', 'INT-1 TS-1 INT-2', 'reactant transition_state_1 intermediate transition_state_2 product', 'cis TS trans', 'S TS1 I TS2 P',
                'IS TS FS', 'E+S ES TS EP', 'start TS final', 'reac ts prod', 'sub ts prod', 'SC TS PC', 'R TS1a TS1b P', 'R-TS S-TS', 'step1_R step1_TS step1_P')):
            for n, name in enumerate(names.split()):
                gau(self.at(str(k), name + '.log'), -158 - n / 1e3 + .05 * bool(re.search('(?i)ts([^a-z]|$)|_state', name) and 'react' not in name.lower()), atoms=chain(20 + 13 * n))
            got = [os.path.basename(s.jobs[0].file)[:-4] for x in qp.load(self.at(str(k))).sets for s in x.states]
            if names == 'R-TS S-TS':                                 # two transition states and nothing else: the lower one comes first
                self.assertEqual(got, ['S-TS', 'R-TS'])
            else:
                self.assertEqual(got, names.split())

    def test_numbers_before_the_names_give_the_order(self):
        for n, name in enumerate(('01_trans', '02_ts', '03_cis')):
            gau(self.at(name + '.log'), -158 - n, atoms=chain(20 + 13 * n))
        self.assertEqual(self.states(), [['trans', 'ts', 'cis']])
        for n, name in enumerate(('2-methylpentane', '3-methylpentane')):
            gau(self.at('isomers', name + '.log'), -158 - n, atoms=chain(20 + 13 * n))
        self.assertEqual(sorted(qp.load(self.at('isomers')).sets[0].states[0].label), sorted('3-methylpentane'))

    def test_transition_state_number_zero(self):
        for n, name in enumerate('R TS_0 P'.split()):
            gau(self.at(name + '.log'), -158 - n / 100, atoms=chain(20 + 13 * n))
        self.assertEqual(self.states(), [['R', 'TS 0', 'P']])

    def test_numbered_pathways_with_reactant_and_product_each(self):
        for n, name in enumerate('R_1 TS_1 P_1 R_2 TS_2 P_2'.split()):
            gau(self.at(name + '.log'), -158 - n / 100, atoms=chain(20 + 13 * n))
        self.assertEqual([[os.path.basename(s.jobs[0].file)[:-4] for s in x.states] for x in qp.load(self.dir).sets], [['R_1', 'TS_1', 'P_1'], ['R_2', 'TS_2', 'P_2']])

    def test_competing_transition_states_start_from_the_same_reactant(self):
        for n, name in enumerate('R TS-endo TS-exo P'.split()):
            gau(self.at(name + '.log'), -158 - n / 100, atoms=chain(20 + 13 * n))
        self.assertEqual([(v, [s.label for s in x]) for v, x in qp.load(self.dir).sets[0].paths()], [('endo', ['R', 'TS-endo', 'P']), ('exo', ['R', 'TS-exo', 'P'])])

    def test_pathways_share_the_states_that_carry_no_extra_word(self):
        for names, want in (
                ('R TS1 endo-IM endo-TS2 exo-IM exo-TS2 P', [('endo', 'R TS1 endo-IM endo-TS2 P'), ('exo', 'R TS1 exo-IM exo-TS2 P')]),
                ('R TS1 IM1 TS2 alt-TS2 P', [('', 'R TS1 IM1 TS2 P'), ('alt', 'R TS1 IM1 alt-TS2 P')]),
                ('R TS1a TS1b P', [('a', 'R TS1a P'), ('b', 'R TS1b P')]),
                ('R TS1a TS1b IM TS2 P', [('a', 'R TS1a IM TS2 P'), ('b', 'R TS1b IM TS2 P')]),
                ('R TS1 TS1b P', [('', 'R TS1 P'), ('b', 'R TS1b P')]),
                ('R TS1 TS1b IM TS2 P', [('', 'R TS1 IM TS2 P'), ('b', 'R TS1b IM TS2 P')]),
                ('R TS1 IM1 TS1b P', [('', 'R TS1 IM1 TS1b P')]),
                ('SM TS-R TS-S R S', [('R', 'SM TS-R R'), ('S', 'SM TS-S S')]),
                ('SM IM TS-R TS-S R S', [('R', 'SM IM TS-R R'), ('S', 'SM IM TS-S S')]),
                ('R TS1 IM1a IM1b TS2a IM2a TS2b P', [('', 'R TS1 IM1a IM1b TS2a IM2a TS2b P')]),
                ('R TS1 IM1 TS2 alt-TS1 P', [('', 'R TS1 IM1 TS2 P'), ('alt', 'R alt-TS1 IM1 TS2 P')]),
                ('1 TS1-2 2 TS2-3 3', [('', '1 TS1-2 2 TS2-3 3')]),
                ('A TS-AB B TS-BC C', [('', 'A TS-AB B TS-BC C')]),
                ('R TS1 IM1a IM1b TS2 P', [('', 'R TS1 IM1a IM1b TS2 P')])):
            p = qp.load({'states': [{'label': x, 'G': k} for k, x in enumerate(names.split())]})
            self.assertEqual([(v, ' '.join(s.label for s in x)) for v, x in p.sets[0].paths()], want)
            qp.figures(p.sets[0])

    def test_order_of_files_with_letters(self):
        for k, (names, ways) in enumerate((
                ('R:0 TS1a:21 TS1b:24 IM:4 TS2:14 P:-9', 'a:R TS1a IM TS2 P, b:R TS1b IM TS2 P'),
                ('R:0 TS1:20 IM1:3 TS2a:11 TS2b:13 Pa:-5 Pb:-7', 'a:R TS1 IM1 TS2a Pa, b:R TS1 IM1 TS2b Pb'),
                ('R:0 RC:-4 TSa:11 TSb:13 PC:-9 P:-7', 'a:R RC TSa PC P, b:R RC TSb PC P'),
                ('R:0 TS1:21 TS1b:24 P:-9', 'b:R TS1b P'),
                ('SM:0 TS-R:21 TS-S:24 R:-9 S:-9', 'R:SM TS-R R, S:SM TS-S S'),
                ('sub:0 TS-r:21 TS-s:24 r:-9 s:-9', 'r:sub TS-r r, s:sub TS-s s'),
                ('R:0 TS1:17 IM1a:15 IM1b:11 TS2a:12 IM2a:13 TS2b:12 IM2b:7 TS3:7 IM3:6 P:-3', ''),
                ('R:0 TS1:15 IM1a:14.4 IM1b:7.3 TS2a:6 IM2a:11.7 TS2b:4.5 IM2b:-1.8 TS3:-6.2 IM3:2.8 P:-9.6', ''))):       # energies that fit no order do not overrule the names
            states = [x.split(':') for x in names.split()]
            for n, (name, E) in enumerate(states):
                gau(self.at(str(k), name + '.log'), -158 + float(E) / 627.5095, '# opt=(ts,calcfc) b3lyp/6-31g(d)' if name[:2] == 'TS' else '# opt b3lyp/6-31g(d)', chain(20 + 13 * n))
            g = qp.load(self.at(str(k))).sets[0]
            self.assertEqual([s.label for s in g.states], [x for x, _ in states])
            self.assertEqual(', '.join('%s:%s' % (v, ' '.join(s.label for s in x)) for v, x in g.paths() if v), ways)

    def test_a_molecule_added_to_every_state_is_no_pathway(self):
        p = qp.load({'states': {'R + H2O': 0, 'TS1 + H2O': 17.1, 'IM1 + H2O': 3.2, 'TS2': 12., 'P': -4.}, 'energy': 'G'})
        self.assertEqual([(v, len(x)) for v, x in p.sets[0].paths()], [('', 5)])
        self.assertEqual([s.ts for s in p.sets[0].states], [False, True, False, True, False])

    def test_transition_states_written_out(self):
        p = qp.load({'states': {'Reactant': 0, 'Transition state': 17.1, '[TS2]‡': 20., 'Product': -4.}, 'energy': 'G'})
        self.assertEqual([s.ts for s in p.sets[0].states], [False, True, True, False])

    def test_a_complex_of_the_reactants_comes_before_the_transition_state(self):
        far, near = WATER + turned(chain(180), shift=(0, 0, 4.)), WATER + turned(chain(180), shift=(0, 0, 1.6))         # near: with a bond between the two
        gau(self.at('water.log'), -76.4, atoms=WATER)
        gau(self.at('butane.log'), -158.0, atoms=chain(180))
        gau(self.at('TS.log'), -234.3, atoms=WATER + turned(chain(150), shift=(0, 0, 3.)))
        gau(self.at('IM.log'), -234.41, atoms=far)
        gau(self.at('P.log'), -234.5, atoms=near)
        self.assertEqual(self.states(), [['butane + water', 'IM', 'TS', 'P']])
        gau(self.at('IM.log'), -234.41, atoms=near)
        gau(self.at('P.log'), -234.5, atoms=turned(near, .4, (0, 0, 0))[:-1] + [(1, 9., 0., 0.)])
        self.assertEqual(self.states(), [['butane + water', 'TS', 'IM', 'P']])

    def test_each_parent_folder_is_a_set_of_its_own(self):
        for k, (group, name) in enumerate((('uncat', 'R'), ('uncat', 'TS'), ('uncat', 'P'), ('cat', 'R'), ('cat', 'TS'), ('cat', 'P'))):
            gau(self.at(group, name, 'opt.log'), -158 - k, '# opt b3lyp/6-31g(d)', chain(30 + 20 * k))
        p = qp.load({'folder': self.dir})
        self.assertEqual([(x.name, [s.label for s in x.states]) for x in p.sets], [('cat', ['R', 'TS', 'P']), ('uncat', ['R', 'TS', 'P'])])

    def test_single_point_on_another_geometry_joins_by_name_and_is_reported(self):
        for name, turn in (('c1', 180), ('c2', 60)):
            gau(self.at(name + '_opt.log'), -158., '# opt b3lyp/6-31g(d)', chain(turn))
            gau(self.at(name + '_sp.log'), -158.5, '# b3lyp/def2tzvp', chain(turn - 8), nbf=99)
        p = qp.load({'folder': self.dir})
        self.assertEqual([len(s.jobs) for s in p.sets[0].states], [2, 2])
        self.assertTrue(any('c1' in c and 'geometry' in c for c in p.sets[0].checks), p.sets[0].checks)

    def test_renumbered_atoms_are_still_the_same_structure(self):
        for name, turn in (('c1', 180), ('c2', 60)):
            gau(self.at(name + '_opt.log'), -158., '# opt b3lyp/6-31g(d)', chain(turn))
            gau(self.at(name + '_freq.log'), -158., '# freq b3lyp/6-31g(d)', turned(chain(turn)[::-1]), ZPE=.13, dH=.14, dG=.10)
        p = qp.load({'folder': self.dir})
        self.assertEqual(([len(s.jobs) for s in p.sets[0].states], len(p.left)), ([2, 2], 0))
        self.assertFalse(any('geometry' in c for c in p.sets[0].checks), p.sets[0].checks)

    def path(self, folder, names, energies, ext='.log'):
        """Optimised structures along a path, one file each."""
        for n, (name, E) in enumerate(zip(names, energies)):
            ts = bool(re.search(r'(?i)(^|[^a-z])ts', name))
            gau(self.at(folder, name + ext), -158 + E / 627.5095, '# opt=(ts,calcfc) freq b3lyp/6-31g(d)' if ts else '# opt freq b3lyp/6-31g(d)', chain(20 + 13 * n),
                (-500. if ts else 100., 300., 3000.), .02, .03, .01)

    def test_a_word_that_some_states_carry_does_not_cut_the_path(self):
        for names, G in (('R_new TS P_new', (0, 15, -10)), ('R_opt2 TS_opt P_opt2', (0, 15, -10)), ('R_complex TS P_complex', (0, 15, -10)), ('cat_R TS cat_P', (0, 15, -10)),
                         ('R_v2 TS1 IM1 TS2_v2 P', (0, 15, 5, 12, -10)), ('R TS_guess2 P', (0, 15, -10))):
            self.path(names, names.split(), G)
            p = qp.load(self.at(names))
            self.assertEqual([[(os.path.basename(s.jobs[0].file)[:-4], round(s.dE, 1)) for s in g.states] for g in p.sets], [list(zip(names.split(), G))])
            self.assertEqual((p.left, [v for v, _ in p.sets[0].paths()]), ([], ['']))

    def test_complexes_of_two_pathways_share_the_reactant(self):
        self.path('', 'R RC-endo TS-endo RC-exo TS-exo P'.split(), (0, -5, 15, -4, 12, -10))
        p = qp.load(self.dir)
        self.assertEqual(len(p.sets), 1)
        self.assertEqual([(v, ' '.join(s.label for s in x)) for v, x in p.sets[0].paths()], [('endo', 'R RC-endo TS-endo P'), ('exo', 'R RC-exo TS-exo P')])
        self.assertEqual([round(s.dE, 1) for s in p.sets[0].states if s.label in ('R', 'RC-endo', 'P')], [0, -5, -10])

    def test_systems_named_by_a_word_each_have_their_reaction(self):
        self.path('', 'WT_R WT_TS WT_P Y8_R Y8_TS Y8_P'.split(), (0, 15, -5, 0, 20, -3))
        self.assertEqual(self.states(), [['R', 'TS', 'P'], ['R', 'TS', 'P']])

    def test_numbers_give_the_order_when_words_repeat(self):
        for names, G in (('1-min 2-ts 3-min 4-ts 5-min', (0, 15, 5, 12, -10)), ('01_react 02_ts 03_int 04_ts 05_int 06_ts 07_prod', (0, 15, 5, 12, 3, 9, -10)),
                         ('1_min 2_ts 4_min', (0, 15, -10)), ('0_react 1_ts 2_prod', (0, 15, -10))):
            self.path(names, names.split(), G)
            g = qp.load(self.at(names)).sets[0]
            self.assertEqual([(os.path.basename(s.jobs[0].file)[:-4], round(s.dE, 1)) for s in g.states], list(zip(names.split(), G)))
            self.assertEqual([v for v, _ in g.paths()], [''])

    def test_numbers_in_the_order_of_calculation_do_not_overrule_the_names(self):
        self.path('', '1_R 2_P 3_TS'.split(), (0, -10, 15))
        self.assertEqual([[os.path.basename(s.jobs[0].file)[:-4] for s in g.states] for g in qp.load(self.dir).sets], [['1_R', '3_TS', '2_P']])

    def test_a_folder_for_every_structure(self):
        for k, files in enumerate((('opt', 'sp1', 'sp2'), ('opt_freq', 'sp_water', 'sp_ccsdt'), ('b3lyp/opt_freq', 'm062x/sp'), ('b3lyp', 'm062x'), ('run1/geometry', 'run2/better energies'))):
            for n, (name, turn) in enumerate((('R', 180), ('TS', 120), ('P', 60))):
                for i, f in enumerate(files):
                    kw = dict(freqs=(-400. if name == 'TS' else 100., 300., 3000.), ZPE=.02, dH=.03, dG=.01) if not i else {'nbf': 99}
                    gau(self.at(str(k), name, *(f + '.log').split('/')), -158 + n / 100 - i / 10, '# opt freq b3lyp/6-31g(d)' if not i else '# m062x/def2tzvp' if i == 1 else '# pbe1pbe/def2tzvp',
                        chain(turn), **kw)
            p = qp.load(self.at(str(k)))
            self.assertEqual([[s.label for s in g.states] for g in p.sets], [['R', 'TS', 'P']], files)
            self.assertIn(p.sets[0].level, ('M06-2X/def2-TZVP//B3LYP/6-31G(d)', 'PBE0/def2-TZVP//B3LYP/6-31G(d)'))

    def test_steps_in_folders_of_their_own(self):
        for name, turn in (('R', 180), ('TS', 120), ('P', 60)):
            gau(self.at(name, '01_opt', 'job.log'), -158, '# opt b3lyp/6-31g(d)', chain(turn))
            gau(self.at(name, '02_freq', 'job.log'), -158, '# freq b3lyp/6-31g(d)', chain(turn), ZPE=.02, dH=.03, dG=.01)
        gau(self.at('IM', '01_opt', 'job.log'), -158, '# opt freq b3lyp/6-31g(d)', chain(90), (100., 300., 3000.), .02, .03, .01)
        self.assertEqual(self.states(), [['R', 'TS', 'IM', 'P']])

    def test_two_levels_with_structures_of_their_own(self):
        """Each level has its own geometries. The paper takes one of them, says so, and the other can be asked for."""
        for name, turn, E in (('R', 180, 0), ('TS', 120, 40), ('P', 60, 10)):
            for word, route, off in (('b3lyp', 'b3lyp/6-31g(d)', 0), ('m062x', 'm062x/6-31g(d)', 4)):
                gau(self.at('%s_%s.log' % (name, word)), -158 - off / 10 + (E + off * (name == 'TS')) / 627.5095, '# opt freq ' + route, chain(turn + off),
                    (-500. if name == 'TS' else 100., 300., 3000.), .02, .03, .01)
        p = qp.load(self.dir)
        self.assertEqual([(g.level, [(s.label, round(s.dE, 1)) for s in g.states]) for g in p.sets], [('B3LYP/6-31G(d)', [('R', 0), ('TS', 40), ('P', 10)])])
        self.assertEqual({(os.path.basename(l.file), l.why) for l in p.left}, {(x + '_m062x.log', 'another structure of %s, optimised at M06-2X/6-31G(d)' % x) for x in ('R', 'TS', 'P')})
        self.assertIn('Structures were also optimised at M06-2X/6-31G(d) (R, TS and P). Ask for that level to see them.', p.sets[0].checks)
        for ask in ({'level': 'M06-2X/6-31G(d)'}, {'sets': [{'states': ['R', 'TS', 'P'], 'level': 'm062x/6-31g(d)'}]}):
            p = qp.load(dict({'folder': self.dir}, **ask))
            self.assertEqual([(g.level, [(s.label, round(s.dE, 1)) for s in g.states]) for g in p.sets], [('M06-2X/6-31G(d)', [('R', 0), ('TS', 44), ('P', 10)])])
            self.assertIn(('TS_b3lyp.log', 'another structure of TS, optimised at B3LYP/6-31G(d)'), {(os.path.basename(l.file), l.why) for l in p.left})

    def test_structures_in_gas_phase_and_solvent(self):
        for name, turn, E in (('R', 180, 0), ('TS', 120, 40), ('P', 60, 10)):
            for word, route, off in (('gas', '', 0), ('smd', ' scrf=(smd,solvent=water)', 4)):
                gau(self.at('%s_%s.log' % (name, word)), -158 + (E - off) / 627.5095, '# opt freq b3lyp/6-31g(d)' + route, chain(turn + off),
                    (-500. if name == 'TS' else 100., 300., 3000.), .02, .03, .01, eps=78.3553 if off else None)
        self.assertEqual([(g.level, len(g.states)) for g in qp.load(self.dir).sets], [('SMD(water)/B3LYP/6-31G(d)', 3)])
        self.assertEqual([(g.level, len(g.states)) for g in qp.load({'folder': self.dir, 'level': 'B3LYP/6-31G(d)'}).sets], [('B3LYP/6-31G(d)', 3)])

    def test_of_two_results_with_one_name_the_better_one_counts(self):
        for name, turn, E, freqs in (('R', 180, 0, (100.,)), ('TS1', 120, 40, (-500., -60.)), ('TS1_final', 124, 38, (-500.,)), ('P', 60, 10, (100.,))):
            gau(self.at(name + '.log'), -158 + E / 627.5095, '# opt freq b3lyp/6-31g(d)', chain(turn), freqs, .02, .03, .01)
        p = qp.load(self.dir)
        self.assertEqual([(s.label, round(s.dE, 1)) for s in p.sets[0].states], [('R', 0), ('TS1', 38), ('P', 10)])
        self.assertEqual([(os.path.basename(l.file), l.why) for l in p.left], [('TS1.log', 'TS1 is taken from TS1_final.log')])

    def test_symmetry_in_the_name_is_not_a_dispersion_correction(self):
        for name, turn in (('tetramer_D2', 180), ('tetramer_D3', 60)):
            gau(self.at(name + '.log'), -158 - turn / 1e5, '# opt b3lyp/6-31g(d)', chain(turn))
        self.assertEqual(self.states(), [['tetramer D2', 'tetramer D3']])
        for name, turn in (('a_D3', 180), ('b_D3', 60)):
            gau(self.at('x', name + '.log'), -158 - turn / 1e5, '# opt b3lyp/6-31g(d) empiricaldispersion=gd3', chain(turn))
        self.assertEqual([s.label for s in qp.load(self.at('x')).sets[0].states], ['a', 'b'])

    def test_folders_named_after_levels_hold_a_set_each(self):
        for level, route in (('b3lyp', '# opt b3lyp/6-31g(d)'), ('m062x', '# opt m062x/6-31g(d)')):
            for n, (name, turn) in enumerate((('R', 180), ('TS', 120), ('P', 60))):
                gau(self.at(level, name + '.log'), -158 + n / 100, route, chain(turn + 5 * (level == 'm062x')))
        self.assertEqual([(g.name, [s.label for s in g.states]) for g in qp.load(self.dir).sets], [('b3lyp', ['R', 'TS', 'P']), ('m062x', ['R', 'TS', 'P'])])

    def test_one_structure_in_the_folder_of_a_system(self):
        self.path('WT', ('R', 'TS1', 'P'), (0, 15, -5))
        self.path('Y8', ('TS1',), (18,))
        self.assertEqual([(g.name, [s.label for s in g.states]) for g in qp.load(self.dir).sets], [('WT', ['R', 'TS1', 'P']), ('Y8', ['TS1'])])

    def test_a_variant_with_its_own_reactant_is_a_set_of_its_own(self):
        for k, name in enumerate(('R', 'TS1', 'P', 'Y8_R', 'Y8_TS1')):
            gau(self.at(name + '.log'), -158 - k / 1e3, atoms=chain(30 + 20 * k))
        p = qp.load({'folder': self.dir})
        self.assertEqual([[s.label for s in x.states] for x in p.sets], [['R', 'TS1', 'P'], ['R', 'TS1']])
        self.assertTrue(p.sets[1].name.endswith('Y8'))

    def test_pathways_that_share_a_reactant(self):
        for k, name in enumerate(('R', 'endo-TS', 'endo-P', 'exo-TS', 'exo-P')):
            gau(self.at(name + '.log'), -158 - k / 1e3, atoms=chain(30 + 20 * k))
        p = qp.load({'folder': self.dir})
        self.assertEqual([(n, [s.label for s in x]) for n, x in p.sets[0].paths()],
                         [('endo', ['R', 'endo-TS', 'endo-P']), ('exo', ['R', 'exo-TS', 'exo-P'])])
        self.assertEqual([s.ts for s in p.sets[0].states], [False, True, True, False, False])

    def test_words_shared_with_the_folder_name_are_dropped(self):
        for k, name in enumerate(('R', 'TS1', 'P')):
            gau(self.at('fix_R150', name + '_R150', 'x.log'), -158 - k / 1e3, atoms=chain(30 + 20 * k))
        self.assertEqual(self.states(), [['R', 'TS1', 'P']])

    def test_no_level_in_common_keeps_the_most_common_one(self):
        for k, route in enumerate(('b3lyp/6-31g(d)', 'b3lyp/6-31g(d)', 'm062x/6-31g(d)', 'pbe1pbe/6-31g(d)', 'tpsstpss/6-31g(d)')):
            gau(self.at('m%d.log' % k), -158 - k / 1e3, '# ' + route, chain(30 + 20 * k))
        p = qp.load({'folder': self.dir})
        self.assertEqual((p.sets[0].level, len(p.sets[0].states), len(p.left)), ('B3LYP/6-31G(d)', 2, 3))

    def test_fragments_are_added_up(self):
        gau(self.at('water.log'), -76.4, atoms=WATER)
        gau(self.at('butane.log'), -158.0, atoms=chain(180))
        gau(self.at('TS.log'), -234.3, atoms=WATER + turned(chain(180), shift=(0, 0, 4.)))
        gau(self.at('product.log'), -234.5, atoms=WATER + turned(chain(60), shift=(0, 0, 3.)))
        p = qp.load({'folder': self.dir})
        self.assertEqual([s.label for s in p.sets[0].states], ['butane + water', 'TS', 'product'])
        self.assertAlmostEqual(p.sets[0].states[1].dE, 0.1 * 627.5094740631, places=6)

    def test_unrelated_molecules_are_listed_without_relative_energies(self):
        gau(self.at('water.log'), -76.4, atoms=WATER)
        gau(self.at('butane.log'), -158.0, atoms=chain(180))
        p = qp.load({'folder': self.dir})
        self.assertEqual((len(p.sets), p.sets[0].type, len(p.sets[0].states)), (1, 'molecules', 2))

    def test_names_are_sorted_as_a_file_manager_does(self):
        want = ['a/R/x.log', 'a/R.log', 'a/R 2.log', 'a/R-2.log', 'a/R_2.log', 'a/R2.log', 'a/R10.log', 'a/Rb.log', 'a/R²3.log', 'b/1.log']
        self.assertEqual(sorted(sorted(want), key=qp.natural), want)

    def test_a_molecule_in_the_sums_of_two_sets(self):
        far = lambda atoms, z: [(a, x, y, w + z) for a, x, y, w in atoms]
        HF, NH3 = [(9, 0., 0., 0.), (1, 0., 0., .92)], [(7, 0., 0., .1), (1, 0., .94, -.27), (1, .81, -.47, -.27), (1, -.81, -.47, -.27)]
        for name, E, atoms in (('water', -76.4, WATER), ('hf', -100.4, HF), ('ammonia', -56.5, NH3), ('ts_hf', -176.77, WATER + far(HF, 3.)), ('p_hf', -176.82, WATER + far(HF, 2.5)),
                               ('ts_ammonia', -132.86, WATER + far(NH3, 3.)), ('p_ammonia', -132.93, WATER + far(NH3, 2.5))):
            gau(self.at(name + '.log'), E, '# opt freq b3lyp/6-31g(d)' if name[:2] != 'ts' else '# opt=ts freq b3lyp/6-31g(d)', atoms, (-500. if name[:2] == 'ts' else 500., 900., 1000.), .02, .03, .01)
            if 'hf' not in name:                                   # one of the two reactions has better energies
                gau(self.at(name + '_sp.log'), E - 1, '# m062x/def2tzvp', atoms, nbf=99)
        p = qp.load(self.dir)
        both = {g.level: {s.label: (round(s.value, 4), sorted(os.path.basename(j.file) for j in s.jobs)) for s in g.basic()} for g in p.sets}
        self.assertEqual(sorted(both), ['B3LYP/6-31G(d)', 'M06-2X/def2-TZVP//B3LYP/6-31G(d)'])
        self.assertEqual(both['B3LYP/6-31G(d)']['water'], (-76.39, ['water.log']))
        self.assertEqual(both['M06-2X/def2-TZVP//B3LYP/6-31G(d)']['water'], (-77.39, ['water.log', 'water_sp.log']))


class Molecules(Folder):
    """Reactions between separate molecules."""
    HCN = [(1, 0., 0., -1.07), (6, 0., 0., 0.), (7, 0., 0., 1.15)]
    CH4 = [(6, 0., 0., 0.), (1, .629, .629, .629), (1, -.629, -.629, .629), (1, -.629, .629, -.629), (1, .629, -.629, -.629)]
    CH3 = [(6, 0., 0., 0.), (1, 0., 1.079, 0.), (1, .934, -.539, 0.), (1, -.934, -.539, 0.)]
    OH = [(8, 0., 0., .108), (1, 0., 0., -.864)]
    O2 = [(8, 0., 0., 0.), (8, 0., 0., 1.21)]
    CO2 = [(6, 0., 0., 0.), (8, 0., 0., 1.16), (8, 0., 0., -1.16)]

    def far(self, atoms, x):
        return [(z, a + x, b, c) for z, a, b, c in atoms]

    def put(self, name, atoms, E, basis='6-31g(d)', post=(), **k):
        """An optimised structure; the energy is the Gibbs energy too."""
        ts = 'TS' in name
        gau(self.at(name + '.log'), E, '# opt%s freq b3lyp/%s' % ('=(ts,calcfc)' * ts, basis), atoms, (-500. if ts else 100., 900., 3000.), .02, .03, 0., post=post, **k)

    def got(self, *source, **k):
        """[[(label, relative energy)]] of all sets."""
        p = self.p = qp.load(*(source or (self.dir,)), **k)
        return [[(s.label, None if s.dE is None else round(s.dE, 1)) for s in g.states] for g in p.sets]

    def test_association_without_a_transition_state(self):
        self.put('R1', self.HCN, -93.42), self.put('R2', WATER, -76.40), self.put('P', self.HCN + self.far(WATER, 1.6), -169.85)
        self.assertEqual(self.got(), [[('R1 + R2', 0), ('P', -18.8)]])
        self.assertEqual((self.p.left, self.p.sets[0].type, self.p.sets[0].checks), ([], 'reaction', ['The number of molecules changes along the reaction. Gibbs energies refer to 1 atm.']))

    def test_reaction_of_separate_molecules_only(self):
        for name, atoms, E in (('CH4', self.CH4, -40.5), ('O2', self.O2, -150.3), ('CO2', self.CO2, -188.5), ('H2O', WATER, -76.4)):
            self.put(name, atoms, E, mult=3 if name == 'O2' else 1)
        self.assertEqual(self.got(), [[('CH4 + 2 O2', 0), ('CO2 + 2 H2O', -125.5)]])
        spec = json.loads(qp.as_input(self.p, self.dir))
        self.assertEqual([x.get('sum') for x in spec['sets'][0]['states']], [None, None, ['CH4', 'O2', 'O2'], None, None, ['CO2', 'H2O', 'H2O']])
        self.assertEqual(self.got(spec), [[('CH4 + 2 O2', 0), ('CO2 + 2 H2O', -125.5)]])

    def test_dimer(self):
        self.put('water', WATER, -76.4), self.put('dimer', WATER + self.far(WATER, 2.9), -152.808)
        self.assertEqual(self.got(), [[('2 water', 0), ('dimer', -5)]])

    def test_molecules_that_make_no_reaction_stay_apart(self):
        self.put('water', WATER, -76.4), self.put('methane', self.CH4, -40.5), self.put('HCN', self.HCN, -93.4)
        self.assertEqual((self.got(), self.p.sets[0].type), ([[('HCN', None), ('methane', None), ('water', None)]], 'molecules'))
        self.put('R', WATER, -76.4), self.put('P', self.CH4 + self.far(WATER, 3), -117.)
        self.assertEqual(self.got({'folder': self.dir, 'states': ['R', 'P']}), [[('R', None), ('P', None)]])
        self.assertIn('R (H2O) and P (CH6O) hold different atoms, so their energies are not compared.', self.p.sets[0].checks)
        self.assertEqual(self.got({'folder': self.dir, 'states': ['R', 'P'], 'type': 'reaction'})[0][1][0], 'P')

    def test_the_most_stable_conformer_of_a_reactant_counts(self):
        for name, d, E in (('A_c1', 0, -93.418), ('A_c2', .03, -93.42)):
            self.put(name, self.HCN[:2] + [(7, 0., d * 10, 1.15)], E)
        self.put('B', WATER, -76.40), self.put('TS', self.HCN + self.far(WATER, 2.4), -169.79), self.put('P', self.HCN + self.far(WATER, 1.6), -169.85)
        self.assertEqual(self.got(), [[('A c2 + B', 0), ('TS', 18.8), ('P', -18.8)], [('A c2', 0), ('A c1', 1.3)]])
        self.assertEqual(self.p.left, [])

    def test_isomers_with_a_catalyst_are_the_two_sides(self):
        self.put('HCN', self.HCN, -93.42), self.put('HNC', [(1, 0., 0., 2.15)] + self.HCN[1:], -93.40), self.put('water', WATER, -76.4)
        self.put('TS', [(1, 1.2, 0., .5)] + self.HCN[1:] + self.far(WATER, 2.6), -169.77)
        self.assertEqual(self.got()[0], [('HNC + water', 0), ('TS', 18.8), ('HCN + water', -12.6)])

    def test_a_sum_that_cannot_be_made_is_explained(self):
        """No file disappears without a reason, and the missing state is named."""
        self.put('CH4', self.CH4, -40.5), self.put('RC', self.CH4 + self.far([(9, 0., 0., 0.)], 3.5), -140.36, mult=2), self.put('TS', self.CH4 + self.far([(9, 0., 0., 0.)], 2), -140.35, mult=2)
        gau(self.at('F.log'), -99.86, atoms=[(9, 0., 0., 0.)], mult=2)
        self.assertEqual(self.got(), [[('RC', 0), ('TS', 6.3)]])
        self.assertEqual([(os.path.basename(x.file), x.why) for x in self.p.left], [('CH4.log', 'only needed for CH4 + F, which was left out'), ('F.log', 'no Gibbs energy (no frequency job)')])
        self.assertIn('CH4 + F was left out, because F has no Gibbs energy (no frequency job).', self.p.sets[0].checks)
        gau(self.at('F.log'), -99.86, '# opt freq m062x/6-31g(d)', [(9, 0., 0., 0.)], mult=2, ZPE=0., dH=0., dG=0.)
        self.assertEqual(self.got(), [[('RC', 0), ('TS', 6.3)]])
        self.assertEqual([(os.path.basename(x.file), x.why) for x in self.p.left], [('CH4.log', 'only needed for CH4 + F, which was left out'), ('F.log', 'no energy at B3LYP/6-31G(d)')])
        self.assertIn('CH4 + F was left out, because F has no energy at B3LYP/6-31G(d).', self.p.sets[0].checks)

    def test_sum_of_a_sum(self):
        self.put('A', self.HCN, -93.42), self.put('B', WATER, -76.40), self.put('C', self.CH4, -40.5), self.put('TS', self.HCN + self.far(WATER, 3) + self.far(self.CH4, 7), -210.29)
        spec = {'folder': self.dir, 'states': [{'label': x, 'files': x + '.log'} for x in 'ABC'] + [{'label': 'AB', 'sum': ['A', 'B']}, {'label': 'all', 'sum': ['AB', 'C']}, {'label': 'TS', 'files': 'TS.log'}]}
        self.assertEqual(self.got(spec), [[('all', 0), ('TS', 18.8)]])
        self.assertEqual(self.got(json.loads(qp.as_input(self.p, self.dir))), [[('all', 0), ('TS', 18.8)]])

    def test_mixed_basis_sets_that_agree_for_every_element(self):
        """The substrate has no metal and so no basis set for one."""
        def basis(*rows):
            out = [' General basis read from cards:  (5D, 7F)']
            for centers, name in rows:
                out += [' Centers: ' + ' '.join('%6d' % c for c in centers), ' ' + name, ' ****']
            return out + ['']
        cat, co = [(46, 0., 0., 0.), (17, 2.3, 0., 0.), (17, -2.3, 0., 0.)], [(6, 0., 0., 1.95), (8, 0., 0., 3.08)]
        for co_basis in ('6-31g(d)', 'genecp', 'other'):
            light, metal = '6-31G(d)', 'LANL2DZ'
            self.put('cat', cat, -1047., 'genecp', basis(([2, 3], light), ([1], metal)))
            self.put('CO', co, -113.3, *(('genecp', basis(([1, 2], light))) if co_basis == 'genecp' else (co_basis if co_basis != 'other' else '6-311g(d)',)))
            self.put('TS', cat + [(6, 0., 0., 2.75), (8, 0., 0., 3.88)], -1160.29, 'genecp', basis(([2, 3, 4, 5], light), ([1], metal)))
            self.put('P', cat + co, -1160.36, 'genecp', basis(([2, 3, 4, 5], light), ([1], metal)))
            if co_basis == 'other':
                self.assertEqual(self.got(), [[('TS', 0), ('P', -43.9)]])
                self.assertEqual([x.why for x in self.p.left], ['only needed for cat + CO, which was left out', 'no energy at B3LYP/6-31G(d)/LANL2DZ(Pd)'])
            else:
                self.assertEqual(self.got(), [[('cat + CO', 0), ('TS', 6.3), ('P', -37.7)]])
                self.assertEqual(self.p.sets[0].level, 'B3LYP/6-31G(d)/LANL2DZ(Pd)')

    def test_separate_molecules_stand_outside_the_complexes(self):
        """Also if their names do not say on which side."""
        ch3 = lambda z: [(6, 0., 0., z), (1, 0., 1.05, z), (1, .91, -.52, z), (1, -.91, -.52, z)]
        for n, at, e, q in (('F', [(9, 0., 0., 0.)], -99.86, -1), ('Cl', [(17, 0., 0., 0.)], -460.30, -1), ('CH3Cl', ch3(0) + [(17, 0., 0., 1.8)], -500.11, 0),
                            ('CH3F', ch3(0) + [(9, 0., 0., 1.4)], -139.74, 0), ('RC', [(9, 0., 0., -2.6)] + ch3(0) + [(17, 0., 0., 1.86)], -600., -1),
                            ('TS', [(9, 0., 0., -2.0)] + ch3(0) + [(17, 0., 0., 2.1)], -599.99, -1), ('PC', [(9, 0., 0., -1.4)] + ch3(0) + [(17, 0., 0., 3.2)], -600.05, -1)):
            self.put(n, at, e, '6-31+g(d)', charge=q)
        self.assertEqual([[x for x, _ in g] for g in self.got()], [['CH3Cl + F', 'RC', 'TS', 'PC', 'CH3F + Cl']])
        self.assertFalse(any('names do not say' in c for c in self.p.sets[0].checks))

    def test_direction_when_the_names_do_not_say_it(self):
        """The higher side is taken as the reactant, and the paper says so."""
        for name, atoms, E in (('CH4', self.CH4, -40.50), ('OH', self.OH, -75.72), ('CH3', self.CH3, -39.83), ('H2O', WATER, -76.414), ('TS', self.CH4 + self.far(self.OH, 2.2), -116.21)):
            self.put(name, atoms, E, mult=1 if name in ('CH4', 'H2O') else 2)
        self.assertEqual(self.got(), [[('CH4 + OH', 0), ('TS', 6.3), ('CH3 + H2O', -15.1)]])
        self.assertIn('The names do not say which side is the reactant. CH4 + OH was taken because it is higher in energy.', self.p.sets[0].checks)
        for k, (names, energies, want, note) in enumerate((
                ('keto TS enol', (0, 30, 14), 'enol TS keto', True), ('cis TS trans', (0, 30, -2), 'cis TS trans', True), ('A TS B', (0, 30, 5), 'A TS B', False),
                ('1 TS 2', (0, 30, 5), '1 TS 2', False), ('R TS enol', (0, 30, 5), 'R TS enol', False), ('keto TS P', (0, 30, 5), 'keto TS P', False),
                ('form-a TS form-b', (0, 30, 5), 'form-a TS form-b', False))):
            for n, (name, E) in enumerate(zip(names.split(), energies)):
                gau(self.at('d%d' % k, name + '.log'), -158 + E / 627.5095, atoms=chain(20 + 13 * n))
            p = qp.load(self.at('d%d' % k))
            self.assertEqual([os.path.basename(s.jobs[0].file)[:-4] for s in p.sets[0].states], want.split())
            self.assertEqual(any('names do not say' in c for c in p.sets[0].checks), note, names)


class Kinds(Folder):
    """What a structure is: a transition state or a minimum, a conformer or another molecule."""
    HCN, HNC = [(1, 0., 0., -1.07), (6, 0., 0., 0.), (7, 0., 0., 1.15)], [(1, 0., 0., 2.15), (6, 0., 0., 0.), (7, 0., 0., 1.15)]

    def put(self, name, atoms, G, ts=False, freqs=None, folder='', **k):
        gau(self.at(folder, name + '.log'), -93 + G / 627.5095, '# opt%s freq b3lyp/6-31g(d)' % ('=(ts,calcfc)' * ts), atoms, freqs or (-500. if ts else 100., 900., 3000.), .02, .03, 0., **k)

    def rows(self, folder='', **k):
        p = self.p = qp.load(dict({'folder': self.at(folder)}, **k))
        return [[(s.label, round(s.dE, 1), bool(s.ts)) for s in g.states] for g in p.sets]

    def test_what_a_transition_state_leads_to(self):
        """TS1_r and TS1_f are the minima at both ends of its reaction path."""
        for k, (a, b) in enumerate((('_r', '_f'), ('_rev', '_fwd'), ('_irc_r', '_irc_f'), ('-reverse', '-forward'), ('r', 'f'))):
            for name, turn, G, ts in (('TS1' + b, 60, -4, 0), ('TS1', 90, 20, 1), ('TS1' + a, 120, 0, 0)):
                self.put(name, chain(turn), G, ts, folder=str(k))
            got = self.rows(str(k))
            self.assertEqual([[x[1:] for x in g] for g in got], [[(0, False), (20, True), (-4, False)]], a)
            self.assertEqual((self.p.sets[0].type, self.p.sets[0].paths()[0][0], self.p.sets[0].checks), ('reaction', '', []))
        for name, turn, G, ts in (('R', 180, 0, 0), ('TS1_r', 170, 1, 0), ('TS1', 120, 15, 1), ('TS1_f', 90, 5, 0), ('TS2_r', 80, 4, 0), ('TS2', 60, 12, 1), ('TS2_f', 40, -8, 0), ('P', 30, -9, 0)):
            self.put(name, chain(turn), G, ts, folder='long')
        self.assertEqual([x[0] for x in self.rows('long')[0]], ['R', 'TS1 r', 'TS1', 'TS1 f', 'TS2 r', 'TS2', 'TS2 f', 'P'])

    def test_a_minimum_with_ts_in_its_name(self):
        self.put('N-Ts-imine', self.HCN, 0), self.put('TS1', [(1, 1.2, 0., .5)] + self.HCN[1:], 30, True), self.put('product', self.HNC, 12)
        self.assertEqual(self.rows(), [[('N-Ts-imine', 0, False), ('TS1', 30, True), ('product', 12, False)]])
        self.assertEqual(self.p.sets[0].checks, [])
        for name, turn, G in (('R', 180, 0), ('endo-TS', 120, 20), ('P', 60, -5)):
            self.put(name, chain(turn), G, folder='b')
        self.assertEqual([x[2] for x in self.rows('b')[0]], [False, False, False])
        self.assertIn('endo-TS has no imaginary mode and was not optimised as a transition state, so it counts as a minimum.', self.p.sets[0].checks)
        for name, turn, G in (('R', 180, 0), ('TS', 120, 20), ('P', 60, -5)):
            self.put(name, chain(turn), G, folder='c')
        self.assertEqual([x[2] for x in self.rows('c')[0]], [False, True, False])
        self.assertIn('TS has 0 imaginary modes; a transition state has one.', self.p.sets[0].checks)

    def test_isomers_have_no_populations(self):
        self.put('HCN', self.HCN, 0), self.put('HNC', self.HNC, 12.3)
        self.assertEqual(self.rows(), [[('HCN', 0, False), ('HNC', 12.3, False)]])
        self.assertEqual((self.p.sets[0].type, self.p.sets[0].states[1].share), ('isomers', None))
        d = qp.compose(self.p)
        text = d.text()
        self.assertIn('Isomers of CHN', qp.auto_title(self.p))
        self.assertIn('Two isomers were calculated at the B3LYP/6-31G(d) level. The most stable by Gibbs energy is HCN.', text)
        self.assertIn('Next is HNC at 12.3 kcal/mol.', text)
        self.assertNotIn('opulation', text)
        self.assertNotIn('onformer', text)
        self.assertEqual(json.loads(qp.as_input(self.p, '.'))['sets'][0]['type'], 'isomers')
        self.assertEqual(sorted(f.kind for f in qp.figures(self.p.sets[0])), ['conformers', 'structures'])
        self.rows(type='conformers')
        self.assertIn('Population', qp.compose(self.p).text())

    def test_spin_states(self):
        for mult, G in ((1, 8.2), (3, 0), (5, 3.4)):
            self.put('fe_%d' % mult, [(26, 0., 0., 0.), (17, 2.2, 0., 0.), (17, -2.2, 0., 0.)], G, mult=mult)
        self.assertEqual([x[1] for x in self.rows()[0]], [0, 3.4, 8.2])
        self.assertIn('Three spin states were calculated', qp.compose(self.p).text())
        self.assertEqual(self.p.sets[0].type, 'isomers')

    def test_hands_and_double_bonds(self):
        """Rotation about a single bond gives conformers; another hand of one centre or Z instead of E another molecule."""
        def pair(a, b, twist):
            out = [(6, 0., 0., 0.), (6, 0., 0., 1.53)]
            for z, up, order, turn in ((-.36, 0., a, 0.), (1.89, 1., b, twist)):
                out += [(e, r * math.cos(math.radians(120 * k + turn)), r * math.sin(math.radians(120 * k + turn)), z) for k, (e, r) in enumerate(order)]
            return out
        def ethene(up):
            return [(6, 0., 0., 0.), (6, 1.33, 0., 0.), (9, -.7, 1.15, 0.), (1, -.55, -.93, 0.), (9 if up else 1, 2.03, 1.15 if up else .93, 0.), (1 if up else 9, 1.88, -.93 if up else -1.15, 0.)]
        H, F, Cl = (1, 1.03), (9, 1.3), (17, 1.7)
        one, other = (H, F, Cl), (F, H, Cl)
        for name, shapes, want in (('turned', [pair(one, one, 60), pair(one, one, 180)], 'conformers'), ('meso', [pair(one, one, 60), pair(one, other, 60)], 'isomers'),
                                   ('mirror', [pair(one, one, 60), [(z, x, -y, w) for z, x, y, w in pair(one, one, 60)]], 'conformers'), ('EZ', [ethene(1), ethene(0)], 'isomers')):
            for k, atoms in enumerate(shapes):
                self.put('abc'[k], atoms, 2 * k, folder=name)
            self.rows(name)
            self.assertEqual(self.p.sets[0].type, want, name)

    def test_typed_numbers_without_structures_are_just_states(self):
        spec = {'energy': 'G', 'states': {'top': -.4, 'bridge': -.6}}
        text = qp.compose(qp.load(spec)).text()
        self.assertIn('Two states were calculated.', text)
        self.assertNotIn('opulation', text)
        self.assertIn('Population', qp.compose(qp.load(spec, type='conformers')).text())


class Steps(Folder):
    """Files that hold more than one job."""

    def several(self, name, *steps):
        """Write jobs one after the other into the same file."""
        text = ''
        for n, (E, k) in enumerate(steps):
            with open(gau(self.at('part'), E, **k), encoding='utf-8') as f:
                text += f.read()
            os.remove(self.at('part'))
        with open(self.at(name), 'w', encoding='utf-8') as f:
            f.write(text)
        return self.at(name)

    def test_automatic_frequency_step_keeps_the_dispersion_correction(self):
        jobs = qp.read_file(self.several('a.log', (-76.4, {'route': '# opt freq b3lyp/6-31g(d) empiricaldispersion=gd3bj'}),
                                         (-76.4, {'route': '#N Geom=AllCheck Guess=TCheck SCRF=Check GenChk RB3LYP/6-31G(d) Freq'})))
        self.assertEqual([j.disp for j in jobs], ['D3(BJ)', 'D3(BJ)'])

    def opt_freq(self, name, E, turn, freqs, ts=False, first=None, G=.1):
        """'opt freq' the way Gaussian runs it, as two steps. first: frequencies printed for the starting geometry (calcfc)."""
        word = 'opt=(ts,calcfc,noeigentest)' if ts else 'opt'
        a, b = self.at('a'), self.at('b')
        gau(a, E, '# %s freq b3lyp/6-31g(d)' % word, chain(turn))
        gau(b, E, '#N Geom=AllCheck Guess=TCheck SCRF=Check GenChk RB3LYP/6-31G(d) Freq', chain(turn), freqs, .13, .14, G)
        with open(a, encoding='utf-8') as f, open(b, encoding='utf-8') as g:
            text, more = f.read(), g.read()
        if first:
            gau(a, E - .02, '# freq b3lyp/6-31g(d)', chain(turn + 9), first, .12, .13, .08)
            with open(a, encoding='utf-8') as f:
                start = f.read()
            text = text.replace(' SCF Done:', start[start.index(' SCF Done:'):start.index(' Normal termination')] + ' SCF Done:')
        with open(self.at(name), 'w', encoding='utf-8') as f:
            f.write(text + ' Link1:  Proceeding to internal job step number  2.\n' + more[more.index(' ---'):])
        os.remove(a)
        os.remove(b)

    def test_opt_and_freq_in_one_job(self):
        self.opt_freq('R.log', -158., 180, (100., 900., 3000.))
        self.opt_freq('TS.log', -157.97, 120, (-600., 900., 3000.), ts=True, first=(-300., -40., 200.), G=.102)
        self.opt_freq('P.log', -158.01, 60, (90., 900., 3000.))
        p = qp.load(self.dir)
        g = p.sets[0]
        self.assertEqual((g.type, g.energy, p.left), ('reaction', 'G', []))
        self.assertEqual([(s.label, round(s.dE, 2), min(s.freqs), sorted(qp.kind(j) for j in s.jobs)) for s in g.states],
                         [('R', 0., 100., ['freq', 'opt']), ('TS', 20.08, -600., ['freq', 'opt']), ('P', -6.28, 90., ['freq', 'opt'])])

    def test_force_constants_of_the_start_are_not_those_of_the_result(self):
        self.opt_freq('TS.log', -157.97, 120, (-600., 900., 3000.), ts=True, first=(-300., -40., 200.))
        with open(self.at('TS.log'), encoding='utf-8') as f:
            text = f.read()
        with open(self.at('TS.log'), 'w', encoding='utf-8') as f:
            f.write(text[:text.index(' Link1:')])
        j = qp.read_file(self.at('TS.log'))[0]
        self.assertEqual((j.opt, j.freq, j.freqs, j.ZPE, j.dG, j.G, j.T, float(j.E)), (True, False, [], None, None, None, None, -157.97))

    def saddle(self, name='TS.log'):
        """Frequencies of a guess, then the search, then the frequencies of the result."""
        k = {'ZPE': .13, 'dH': .14}
        return self.several(name, (-157.95, dict(k, route='# freq b3lyp/6-31g(d)', atoms=chain(110), dG=.09, freqs=(-300., 200.))),
                            (-157.97, {'route': '# opt=(ts,readfc) b3lyp/6-31g(d)', 'atoms': chain(120), 'start': chain(110)}),
                            (-157.97, dict(k, route='# freq b3lyp/6-31g(d)', atoms=chain(120), dG=.10, freqs=(-600., 200.))))

    def test_frequencies_of_the_guess_are_not_those_of_the_state(self):
        self.saddle()
        for name, E, turn in (('R', -158., 180), ('P', -158.01, 60)):
            gau(self.at(name + '.log'), E, '# opt freq b3lyp/6-31g(d)', chain(turn), ZPE=.13, dH=.14, dG=.1, freqs=(100., 200.))
        p = qp.load({'folder': self.dir})
        ts = next(s for s in p.sets[0].states if s.label == 'TS')
        self.assertAlmostEqual(ts.value, -157.87, places=6)
        self.assertEqual((min(ts.freqs), p.left), (-600., []))

    def test_the_same_for_files_named_in_the_input(self):
        self.saddle('x7.log')
        gau(self.at('x1.log'), -158., '# opt freq b3lyp/6-31g(d)', chain(180), ZPE=.13, dH=.14, dG=.1, freqs=(100., 200.))
        p = qp.load({'folder': self.dir, 'states': [{'label': 'R', 'files': 'x1.log'}, {'label': 'TS', 'files': 'x7.log'}]})
        self.assertAlmostEqual(p.sets[0].states[1].dE, .03 * 627.5094740631, places=4)

    def both_ways(self, spec=None):
        """[label, files, energy] from the folder, which must be the same when the written input is read again."""
        p = qp.load(spec or self.dir)
        q = qp.load(json.loads(qp.as_input(p, p.root)))
        out = [[[(s.label, [os.path.relpath(f, self.dir) for f in s.files], round(s.value, 5)) for s in g.states] for g in x.sets] for x in (p, q)]
        self.assertEqual(out[0], out[1])
        self.assertEqual([(x.file, x.why) for x in p.left], [(x.file, x.why) for x in q.left])
        return p, out[0]

    def test_one_file_for_a_molecule_and_its_ion(self):
        self.several('water.log', (-76.4, {}), (-75.95, {'charge': 1, 'mult': 2}))
        self.assertEqual(self.both_ways()[1], [[('water', ['water.log#1'], -76.4), ('water (+1)', ['water.log#2'], -75.95)]])

    def test_one_file_for_two_spin_states(self):
        self.several('O2.log', (-150.3, {'mult': 3}), (-150.24, {'mult': 1}), (-149.9, {'charge': 1, 'mult': 2}), (-149.8, {'charge': 1, 'mult': 4}))
        p, got = self.both_ways()
        self.assertEqual(got, [[('O2', ['O2.log#1'], -150.3), ('O2 singlet', ['O2.log#2'], -150.24)], [('O2', ['O2.log#3'], -149.9), ('O2 quartet', ['O2.log#4'], -149.8)]])
        self.assertTrue(p.sets[1].name.endswith('H2O (+1)'), p.sets[1].name)

    def test_structures_one_after_the_other_in_one_file(self):
        """A job that starts somewhere else than the last one ended is about another structure."""
        opt, freq = '# opt b3lyp/6-31g(d)', {'route': '# freq b3lyp/6-31g(d)', 'freqs': (100., 900.), 'ZPE': .1, 'dH': .11, 'dG': .08}
        self.several('confs.log', *[(-158 + k / 1e3, {'route': opt, 'atoms': chain(turn), 'start': chain(turn + 8)}) for k, turn in enumerate((180, 65, 90))])
        p, got = self.both_ways()
        self.assertEqual(got, [[('confs 1', ['confs.log#1'], -158.), ('confs 2', ['confs.log#2'], -157.999), ('confs 3', ['confs.log#3'], -157.998)]])
        self.assertEqual((p.sets[0].type, p.left, p.used), ('conformers', [], 1))
        with self.assertRaises(qp.InputError) as e:
            qp.load({'folder': self.dir, 'states': [{'label': 'anti', 'files': 'confs.log'}]})
        self.assertEqual(str(e.exception), 'anti: the files hold different structures: confs.log#1 (C4H2, charge 0, multiplicity 1), confs.log#2 (C4H2, charge 0, multiplicity 1), '
                                           'confs.log#3 (C4H2, charge 0, multiplicity 1). Name the one you mean, such as "confs.log#1".')
        p = qp.load({'folder': self.dir, 'states': [{'label': 'anti', 'files': 'confs.log#1'}, {'label': 'gauche', 'files': 'confs.log#2'}]})
        self.assertEqual(([(s.label, round(s.value, 3)) for s in p.sets[0].states], [os.path.basename(x.file) for x in p.left]), ([('anti', -158.), ('gauche', -157.999)], ['confs.log#3']))
        self.several('confs.log', *[x for k, turn in enumerate((180, 65)) for x in (
            (-158 + k / 1e3, {'route': opt, 'atoms': chain(turn), 'start': chain(turn + 8)}), (-158 + k / 1e3, dict(freq, atoms=chain(turn))))],
            (-158.4, {'route': '# m062x/def2tzvp', 'atoms': chain(180), 'nbf': 50}), (-158.38, {'route': '# m062x/def2tzvp', 'atoms': chain(65), 'nbf': 50}))
        self.assertEqual(self.both_ways()[1], [[('confs 1', ['confs.log#%d' % k for k in (1, 2, 5)], -158.32), ('confs 2', ['confs.log#%d' % k for k in (3, 4, 6)], -158.3)]])

    def test_a_structure_that_is_optimised_again(self):
        """Another level, or a step away from an imaginary mode, is still the same structure."""
        opt, freq = '# opt b3lyp/6-31g(d)', {'route': '# freq b3lyp/6-31g(d)', 'ZPE': .1, 'dH': .11, 'dG': .08}
        self.several('A.log', (-157.9, {'route': '# opt hf/3-21g', 'atoms': chain(70), 'start': chain(80), 'nbf': 9}), (-158., {'route': opt, 'atoms': chain(62), 'start': chain(70)}),
                     (-158., dict(freq, atoms=chain(62), freqs=(100., 900.))))
        self.several('B.log', (-158., {'route': opt, 'atoms': chain(120), 'start': chain(130)}), (-158., dict(freq, atoms=chain(120), freqs=(-80., 900.))),
                     (-158.01, {'route': opt, 'atoms': chain(170), 'start': chain(126)}), (-158.01, dict(freq, atoms=chain(170), freqs=(90., 900.))))
        p = qp.load(self.dir)
        self.assertEqual([(s.label, round(s.value, 3)) for s in p.sets[0].states], [('B', -157.93), ('A', -157.92)])
        self.assertEqual({x.why for x in p.left}, {'earlier step of B'} if p.left else set())

    def test_a_second_molecule_in_the_file_of_a_state(self):
        for name, E, turn in (('R', -158., 180), ('TS', -157.97, 120)):
            gau(self.at(name + '.log'), E, '# opt=(ts,calcfc) b3lyp/6-31g(d)' if name == 'TS' else '# opt b3lyp/6-31g(d)', chain(turn))
        self.several('P.log', (-158.01, {'route': '# opt b3lyp/6-31g(d)', 'atoms': chain(60)}), (-76.4, {}))
        p, got = self.both_ways()
        self.assertEqual(got, [[('R', ['R.log'], -158.), ('TS', ['TS.log'], -157.97), ('P', ['P.log#1'], -158.01)]])
        self.assertEqual([(os.path.basename(x.file), x.why) for x in p.left], [('P.log#2', 'another composition (H2O) than the rest of the set')])
        with self.assertRaises(qp.InputError) as e:
            qp.load({'folder': self.dir, 'states': ['R', 'TS', {'label': 'P', 'files': '[P].log'}]})
        self.assertEqual(str(e.exception), 'P: the files hold different structures: P.log#1 (C4H2, charge 0, multiplicity 1), P.log#2 (H2O, charge 0, multiplicity 1). '
                                           'Name the one you mean, such as "P.log#1".')
        for spec in ({'folder': self.dir}, {}):
            q = qp.load(dict(spec, states=[{'label': 'B', 'files': self.at('P.log#2')}, {'label': 'A', 'files': self.at('P.log#1')}]))
            self.assertEqual([(s.label, round(s.value, 4)) for s in q.sets[0].states], [('B', -76.4), ('A', -158.01)])

    def test_sets_of_a_molecule_and_its_ion_have_names_of_their_own(self):
        for name, E, turn in (('R', -158., 180), ('TS', -157.97, 120), ('P', -158.01, 60)):
            for more, charge in (('', 0), ('_ox', 1)):
                gau(self.at(name + more + '.log'), E + .3 * charge, '# opt=(ts,calcfc) b3lyp/6-31g(d)' if name == 'TS' else '# opt b3lyp/6-31g(d)', chain(turn), charge=charge, mult=1 + charge)
        folder = os.path.basename(self.dir).replace('_', ' ')
        self.assertEqual([g.name for g in qp.load(self.dir).sets], [folder + ', C4H2', folder + ', C4H2 (+1)'])

    def test_files_of_two_molecules_cannot_be_one_state(self):
        gau(self.at('a.log'), -158., atoms=chain(180))
        gau(self.at('b.log'), -76.4, atoms=WATER)
        with self.assertRaises(qp.InputError) as e:
            qp.load({'folder': self.dir, 'states': [{'label': 'R', 'files': '*.log'}]})
        self.assertIn('different', str(e.exception))


class Energies(Folder):
    def one(self, **k):
        return qp.load(dict({'folder': self.dir}, **k)).sets[0]

    def freq(self, name, E, turn, route='# freq b3lyp/6-31g(d)', G=.100, **k):
        gau(self.at(name + '_freq.log'), E, route, chain(turn), ZPE=.130, dH=.140, dG=G, **dict({'freqs': (100., 200., 300.)}, **k))

    def test_the_level_that_all_states_have(self):
        """README: the best level that all states have. A better one that only some have is mentioned."""
        for name, turn, E in (('R', 180, 0), ('TS', 120, 40), ('P', 60, 10)):
            gau(self.at(name + '.log'), -158 + E / 627.5095, '# opt freq b3lyp/6-31g(d)', chain(turn), (-500. if name == 'TS' else 100., 300., 3000.), .02, .03, .01)
            if name != 'P':
                gau(self.at(name + '_cc.log'), -157.5, '# ccsd(t)/cc-pvtz', chain(turn), nbf=99, label='RHF', post=[' CCSD(T)= %.11fD+03' % (-.158 + E / 627509.5)])
        p = qp.load(self.dir)
        g = p.sets[0]
        self.assertEqual((g.level, [(s.label, round(s.dE, 1)) for s in g.states]), ('B3LYP/6-31G(d)', [('R', 0), ('TS', 40), ('P', 10)]))
        self.assertIn('CCSD(T)/cc-pVTZ energies are missing for P, so B3LYP/6-31G(d) was used.', g.checks)
        g = qp.load({'folder': self.dir, 'level': 'CCSD(T)/cc-pVTZ'}).sets[0]
        self.assertEqual([s.label for s in g.states], ['R', 'TS'])

    def test_the_gas_phase_level_asked_for_has_no_solvation_energy(self):
        for name, turn, E in (('R', 180, 0), ('TS', 120, 40), ('P', 60, 10)):
            gau(self.at(name + '.log'), -158 + E / 627.5095, '# opt freq b3lyp/6-31g(d)', chain(turn), (-500. if name == 'TS' else 100., 300., 3000.), .02, .03, .01)
            gau(self.at(name + '_smd.log'), -158.02 + (E - 7 * (name == 'P')) / 627.5095, '# b3lyp/6-31g(d) scrf=(smd,solvent=water)', chain(turn), eps=78.3553)
        for level, want, text in (('', 3, 'SMD(water)/B3LYP/6-31G(d)//B3LYP/6-31G(d)'), ('B3LYP/6-31G(d)', 10, 'B3LYP/6-31G(d)')):
            g = qp.load({'folder': self.dir, 'level': level} if level else self.dir).sets[0]
            self.assertEqual((round(g.states[-1].dE, 1), g.level), (want, text))

    def test_orbital_energies_belong_to_the_level_of_the_table(self):
        orbitals = [' Alpha  occ. eigenvalues --  -19.1  -0.%d', ' Alpha virt. eigenvalues --    0.%d   0.2']
        for name, atoms in (('water', WATER), ('butane', chain(180))):
            gau(self.at(name + '.log'), -158, '# opt freq b3lyp/6-31g(d)', atoms, (100., 300., 3000.), .02, .03, .01, post=[x % n for x, n in zip(orbitals, (25, 10))])
            gau(self.at(name + '_sp.log'), -158.2, '# m062x/def2tzvp', atoms, nbf=99, post=[x % n for x, n in zip(orbitals, (31, 15))] if name == 'water' else ())
        text = qp.compose(qp.load(self.dir)).text()
        self.assertNotIn('HOMO', text)                             # one molecule has none at the level of the energies
        gau(self.at('butane_sp.log'), -158.2, '# m062x/def2tzvp', chain(180), nbf=99, post=[x % n for x, n in zip(orbitals, (31, 15))])
        text = qp.compose(qp.load(self.dir)).text()
        self.assertIn('−8.44\t4.08\t12.52', text)

    def test_a_level_that_only_one_set_has(self):
        for folder, sp in (('one', True), ('two', False)):
            for name, turn, E in (('R', 180, 0), ('TS', 120, 40), ('P', 60, 10)):
                gau(self.at(folder, name + '.log'), -158 + E / 627.5095, '# opt b3lyp/6-31g(d)', chain(turn + 3 * sp))
                if sp:
                    gau(self.at(folder, name + '_sp.log'), -158.2 + E / 600, '# m062x/def2tzvp', chain(turn + 3), nbf=99)
        p = qp.load({'folder': self.dir, 'level': 'M06-2X/def2-TZVP'})
        self.assertEqual([(g.name, len(g.states)) for g in p.sets], [('one', 3)])
        self.assertEqual({(l.file, l.why) for l in p.left}, {(self.at('two', x + '.log'), 'no energy at M06-2X/def2-TZVP') for x in ('R', 'TS', 'P')})
        with self.assertRaisesRegex(qp.InputError, 'No energies at "PBE0". Levels found: B3LYP/6-31G.d., M06-2X/def2-TZVP'):
            qp.load({'folder': self.dir, 'level': 'PBE0'})

    def test_printed_gibbs_energy_is_used_as_it_stands(self):
        self.freq('a', -158.00, 180)
        self.freq('b', -157.999, 60)
        s = self.one()
        self.assertEqual((s.energy, s.unit), ('G', 'kcal/mol'))
        self.assertAlmostEqual(s.states[1].dE, 0.62751, places=4)
        self.assertIn('Sum of electronic and thermal Free Energies', s.states[0].value.src.text)

    def test_better_single_point_plus_correction(self):
        for name, E, turn, sp in (('a', -158., 180, -158.300), ('b', -157.999, 60, -158.298)):
            self.freq(name, E, turn, G=.100 if name == 'a' else .101)
            gau(self.at(name + '_sp.log'), sp, '# b3lyp/def2tzvp', chain(turn), nbf=99)
        s = self.one()
        self.assertAlmostEqual(s.states[0].value, -158.2, places=6)
        self.assertAlmostEqual(s.states[1].dE, .003 * 627.5094740631, places=4)
        self.assertEqual(s.level, 'B3LYP/def2-TZVP//B3LYP/6-31G(d)')
        self.assertEqual([x.src.line > 0 for x in s.states[0].value.parts], [True, True])

    def test_solvation_from_a_pair_at_the_lower_level(self):
        for name, turn, sp, solv in (('a', 180, -158.300, -158.010), ('b', 60, -158.298, -158.014)):
            self.freq(name, -158., turn)
            gau(self.at(name + '_sp.log'), sp, '# b3lyp/def2tzvp', chain(turn), nbf=99)
            gau(self.at(name + '_solv.log'), solv, '# b3lyp/6-31g(d) scrf=(smd,solvent=water)', chain(turn), eps=78.3553)
        s = self.one()
        self.assertEqual([x.label for x in s.states], ['b', 'a'])
        self.assertAlmostEqual(s.states[0].value, -158.298 - .014 + .100, places=6)
        self.assertAlmostEqual(s.states[1].value, -158.300 - .010 + .100, places=6)

    def test_solvent_in_the_better_single_point_needs_no_extra_term(self):
        for name, turn, sp in (('a', 180, -158.300), ('b', 60, -158.298)):
            self.freq(name, -158., turn)
            gau(self.at(name + '_sp.log'), sp, '# b3lyp/def2tzvp scrf=smd', chain(turn), nbf=99, eps=78.3553)
        s = self.one()
        self.assertAlmostEqual(s.states[0].value, -158.2, places=6)
        self.assertIn('SMD(water)', s.level)

    def test_frozen_atoms_switch_to_zero_point_energies(self):
        for name, turn, n in (('R', 180, 18), ('TS', 120, 23), ('P', 60, 19)):
            self.freq(name, -158., turn, freqs=[-30. - k for k in range(n)] + [100.])
        s = self.one()
        self.assertEqual(s.energy, 'E0')
        self.assertTrue(any('imaginary' in c for c in s.checks), s.checks)

    def test_state_without_the_common_level_is_left_out_with_the_reason(self):
        for name, turn in (('a', 180), ('b', 60), ('c', 90)):
            self.freq(name, -158. + turn / 1e5, turn)
            if name != 'c':
                gau(self.at(name + '_sp.log'), -158.3 + turn / 1e5, '# b3lyp/def2tzvp', chain(turn), nbf=99)
        p = qp.load({'folder': self.dir, 'level': 'B3LYP/def2-TZVP'})
        self.assertEqual([s.label for s in p.sets[0].states], ['b', 'a'])
        self.assertEqual([x.why for x in p.left], ['no energy at B3LYP/def2-TZVP'])
        g = qp.load({'folder': self.dir}).sets[0]
        self.assertEqual(([s.label for s in g.states], g.level), (['b', 'c', 'a'], 'B3LYP/6-31G(d)'))
        self.assertIn('B3LYP/def2-TZVP energies are missing for c, so B3LYP/6-31G(d) was used.', g.checks)

    def test_populations(self):
        self.freq('a', -158., 180)
        self.freq('b', -158. + 298.15 * 3.166811563e-6, 60)
        s = self.one()
        self.assertAlmostEqual(s.states[0].share, 1 / (1 + math.exp(-1)), places=3)
        self.assertAlmostEqual(sum(x.share for x in s.states), 1, places=12)

    def test_duplicates_are_left_out_and_mirror_images_kept(self):
        self.freq('g1', -158., 60)
        gau(self.at('g2_freq.log'), -158.00000001, '# freq b3lyp/6-31g(d)', turned(chain(60.5)), ZPE=.13, dH=.14, dG=.1, freqs=(100.,))
        gau(self.at('g3_freq.log'), -158., '# freq b3lyp/6-31g(d)', turned(mirror(chain(60))), ZPE=.13, dH=.14, dG=.1, freqs=(100.,))
        self.freq('t', -158.002, 180)
        p = qp.load({'folder': self.dir})
        self.assertEqual(sorted(s.label for s in p.sets[0].states), ['g1', 'g3', 't'])
        self.assertEqual([x.why for x in p.left], ['same structure as g1'])

    def test_one_state_left_is_a_molecule_not_a_set_of_conformers(self):
        self.freq('g1', -158., 60)
        self.freq('g2', -158.00000001, 63)
        s = self.one()
        self.assertEqual(([x.label for x in s.states], s.type, s.states[0].dE, s.states[0].share), (['g1'], 'single', None, None))

    def test_missing_mirror_image_is_reported(self):
        self.freq('t', -158.002, 180)
        self.freq('g', -158., 60)
        self.assertTrue(any('mirror image' in c for c in self.one().checks), self.one().checks)

    def test_quasi_harmonic_entropy_is_that_of_orca(self):
        """ORCA prints the vibrational entropy with the same treatment of low modes."""
        j = job('orca6_freq.out')
        kT = qp.KB_EH * j.T
        plain = sum(x / math.expm1(x) - math.log1p(-math.exp(-x)) for x in (f / 219474.6313632 / kT for f in j.freqs if f > 0)) * kT
        self.assertGreater(plain - .01029271, 9e-4)
        self.assertAlmostEqual(plain + qp.quasi_harmonic(j.freqs, j.T), .01029271, delta=1e-6)

    def test_kilojoule_and_reference(self):
        self.freq('a', -158., 180)
        self.freq('b', -157.999, 60)
        s = self.one(unit='kJ/mol', reference='b')
        self.assertAlmostEqual([x for x in s.states if x.label == 'a'][0].dE, -2.6255, places=4)

    def test_electronic_energies_when_there_is_nothing_else(self):
        gau(self.at('a.log'), -158., atoms=chain(180))
        gau(self.at('b.log'), -157.99, atoms=chain(60))
        s = self.one()
        self.assertEqual((s.energy, s.type), ('E', 'conformers'))

    def test_energy_can_be_chosen(self):
        self.freq('a', -158., 180)
        self.freq('b', -157.999, 60, G=.090)
        self.assertAlmostEqual(self.one(energy='E').states[1].dE, .62751, places=4)
        with self.assertRaises(qp.InputError):
            self.one(energy='F')

    def test_transition_state_checks(self):
        self.freq('R', -158., 180)
        self.freq('TS1', -157.98, 120, route='# opt=(ts,calcfc) freq b3lyp/6-31g(d)', freqs=(-500., 100., 200.))
        self.freq('TS2', -157.97, 100, route='# opt=(ts,calcfc) freq b3lyp/6-31g(d)', freqs=(-500., -80., 200.))
        self.freq('P', -158.01, 60, freqs=(-20., 100., 200.))
        checks = self.one().checks
        self.assertTrue(any('TS2' in c and '2 imaginary' in c for c in checks), checks)
        self.assertTrue(any('P ' in c and '1 imaginary' in c for c in checks), checks)
        self.assertFalse(any('TS1' in c for c in checks), checks)


class Conditions(Folder):
    """Temperature, pressure and level of the frequency jobs."""
    STATES = (('R', -158., 180, 50.), ('TS', -157.97, 120, -600.), ('P', -158.01, 60, 60.))

    def jobs(self, end='', route='# freq b3lyp/6-31g(d)', names='R TS P', dG=.1, ts=.01, folder='', **k):
        for name, E, turn, f in self.STATES:
            if name in names.split():
                gau(self.at(folder, name + end + '.log'), E, route, chain(turn), (f, 900., 3000.), .13, .14, dG + ts * (name == 'TS'), **k)

    def climb(self, g):
        return [s.label for s in g.states], g.T, round(g.states[1].dE, 1)

    def test_two_temperatures(self):
        """That of the paper is 298.15 K, or the one asked for; the files of both stay in the input that is written."""
        self.jobs('_freq_298K')
        self.jobs('_freq_373K', dG=.08, ts=.02, T=373.15)
        for T, other in ((None, '373'), (298.15, '373'), (373.15, '298')):
            p = qp.load(self.dir, **({'temperature': T} if T else {}))
            self.assertEqual(self.climb(p.sets[0]), (['R', 'TS', 'P'], T or 298.15, 31.4 if T == 373.15 else 25.1))
            self.assertEqual({(os.path.basename(l.file), l.why) for l in p.left}, {('%s_freq_%sK.log' % (x, other), 'frequencies at %s.15 K, where %s.15 K is used' % (other, 671 - int(other))) for x in ('R', 'TS', 'P')})
            self.assertEqual(qp.view(p)['sets'][0]['temperatures'], [298.15, 373.15])
            d = json.loads(qp.as_input(p, '.'))
            self.assertEqual(d['sets'][0]['states'][1]['files'], ['TS_freq_298K.log', 'TS_freq_373K.log'])
            d['sets'][0]['temperature'] = 373.15
            with open(self.at('paper.json'), 'w', encoding='utf-8') as f:
                json.dump(d, f)
            self.assertEqual(self.climb(qp.load(self.at('paper.json')).sets[0]), (['R', 'TS', 'P'], 373.15, 31.4))
            os.remove(self.at('paper.json'))
        with self.assertRaisesRegex(qp.InputError, 'at 298.15 and 373.15 K. For 310.00 K, run the frequency jobs again'):
            qp.load(self.dir, temperature=310)

    def again(self, p):
        """The paper that the written input gives."""
        with open(self.at('paper.json'), 'w', encoding='utf-8') as f:
            f.write(qp.as_input(p, '.'))
        q = qp.load(self.at('paper.json'))
        self.assertEqual([(s.label, s.value) for g in q.sets for s in g.states], [(s.label, s.value) for g in p.sets for s in g.states])
        self.assertEqual([g.level for g in q.sets], [g.level for g in p.sets])
        return q

    def test_the_written_input_of_structures_at_different_temperatures(self):
        """The paper says that they differ, and its input gives the same paper."""
        self.jobs(names='R TS')
        self.jobs(names='P', T=373.15)
        p = qp.load(self.dir)
        for x in (p, self.again(p)):
            self.assertIn('Frequency jobs use different temperatures: 298.15, 373.15 K.', x.sets[0].checks)

    def half_with_frequencies(self, route, every='', **k):
        """R, TS and P have frequencies and an energy that A, B and C lack."""
        for name, turn, E, f in (('R', 180, 0., 400.), ('TS', 120, .03, -500.), ('P', 60, -.01, 400.), ('A', 20, .01, 0), ('B', 90, .01, 0), ('C', 150, .01, 0)):
            if f:
                gau(self.at(name + '.log'), -158. + E, '# opt freq b3lyp/6-31g(d)', chain(turn), (f, 900., 3000.), .13, .14, .1)
                gau(self.at(name + '_more.log'), -158.1 + 2 * E, route, chain(turn), **k)
            else:
                gau(self.at(name + '.log'), -158. + E, '# b3lyp/6-31g(d)', chain(turn))
            if every:
                gau(self.at(name + '_sp.log'), -158.2 + E, every, chain(turn), nbf=99)
        p = qp.load(self.dir)
        self.assertEqual((self.climb(p.sets[0]), p.sets[0].checks, {l.why for l in p.left}), (
            (['R', 'TS', 'P'], 298.15, 37.7), [], {'no Gibbs energy (no frequency job)'}))
        self.again(p)
        return p.sets[0]

    def test_structures_without_frequencies_have_no_say_in_the_level(self):
        """They cannot be in a diagram of Gibbs energies, whatever the level."""
        self.assertEqual(self.half_with_frequencies('# m062x/def2tzvp', nbf=99).level, 'M06-2X/def2-TZVP//B3LYP/6-31G(d)')

    def test_structures_without_frequencies_have_no_say_in_the_solvation(self):
        g = self.half_with_frequencies('# b3lyp/6-31g(d) scrf=(smd,solvent=water)', '# m062x/def2tzvp', eps=78.3553)
        self.assertEqual((g.level, g.states[0].E.how), ('M06-2X/def2-TZVP//B3LYP/6-31G(d)', 'E + E(solvent) − E(gas)'))

    def test_the_written_input_when_a_state_that_is_gone_decided_on_the_level(self):
        """Water has no solvation energy, and is gone because HCN has no frequencies. The input gives the same paper, and says so."""
        HCN, far = [(1, 0., 0., -1.07), (6, 0., 0., 0.), (7, 0., 0., 1.15)], lambda x: [(z, a + x, b, c) for z, a, b, c in WATER]
        for name, atoms, E, G, f in (('HCN', HCN, -93.4, None, 0), ('water', WATER, -76.4, .01, 400.), ('RC', HCN + far(3.), -169.81, .05, 400.), ('TS', HCN + far(2.), -169.78, .05, -500.)):
            gau(self.at(name + '.log'), E, '# opt freq b3lyp/6-31g(d)' if f else '# opt b3lyp/6-31g(d)', atoms, *(((f, 900., 3000.), .06, .07, G) if f else ()))
            gau(self.at(name + '_sp.log'), E - .1, '# m062x/def2tzvp', atoms, nbf=99)
            if name != 'water':
                gau(self.at(name + '_smd.log'), E - .01 * len(name), '# b3lyp/6-31g(d) scrf=(smd,solvent=water)', atoms, eps=78.3553)
        p = qp.load(self.dir)
        g, = p.sets
        self.assertEqual(([(s.label, round(s.dE, 1)) for s in g.states], g.level), ([('RC', 0), ('TS', 18.8)], 'M06-2X/def2-TZVP//B3LYP/6-31G(d)'))
        self.assertIn('HCN + water was left out, because HCN has no Gibbs energy (no frequency job).', g.checks)
        q = self.again(p)
        why = {os.path.basename(l.file): l.why for l in p.left}
        self.assertEqual(why['TS_smd.log'], 'level not used (SMD(water)/B3LYP/6-31G(d))')
        self.assertEqual({os.path.basename(l.file): l.why for l in q.left}, why)

    def test_frequencies_at_another_level_than_the_rest(self):
        """Such a structure is left out for that reason, and does not pull the others down to the level that all have."""
        low, high = '# opt freq b3lyp/6-31g(d)', '# opt freq m062x/def2tzvp'
        for name, turn, E, f in (('R', 180, 0., 400.), ('TS', 120, .03, -500.), ('P', 60, -.01, 400.)):
            gau(self.at(name + '.log'), -158.2 + E, high, chain(turn), (f, 900., 3000.), .13, .14, .1, nbf=99)
            gau(self.at(name + '_sp.log'), -158. + 2 * E, '# b3lyp/6-31g(d)', chain(turn))
        gau(self.at('IM.log'), -158., low, chain(90), (400., 900., 3000.), .13, .14, .1)
        p = qp.load(self.dir)
        self.assertEqual((self.climb(p.sets[0]), p.sets[0].level, p.sets[0].checks), ((['R', 'TS', 'P'], 298.15, 18.8), 'M06-2X/def2-TZVP', []))
        self.assertEqual([(os.path.basename(l.file), l.why) for l in p.left if '_sp' not in l.file], [('IM.log', 'no energy at M06-2X/def2-TZVP')])
        self.again(p)
        gau(self.at('IM.log'), -158.2, high, chain(90), (400., 900., 3000.), .13, .14, .1, nbf=99)
        gau(self.at('P.log'), -158.01, low, chain(60), (400., 900., 3000.), .13, .14, .1)
        gau(self.at('P_sp.log'), -158.21, '# m062x/def2tzvp', chain(60), nbf=99)
        p = qp.load(self.dir)
        self.assertEqual((sorted(s.label for s in p.sets[0].states), p.sets[0].level), (['IM', 'R', 'TS'], 'M06-2X/def2-TZVP'))
        self.assertEqual({l.why for l in p.left if os.path.basename(l.file).startswith('P')}, {'frequencies at B3LYP/6-31G(d), where M06-2X/def2-TZVP is used'})

    def test_copies_of_a_conformer_have_no_say_in_the_level(self):
        """Of two that ended in the same minimum, the one with more energies stays. The other needs no single point."""
        for name, turn, E in (('c1', 63, 0.), ('c2', 180, -.002), ('c3', 60, 0.), ('c4', 177, -.002)):
            gau(self.at(name + '.log'), -158. + E, '# opt freq b3lyp/6-31g(d)', chain(turn), (400., 900., 3000.), .13, .14, .1)
            if name in ('c2', 'c3'):
                gau(self.at(name + '_sp.log'), -158.2 + 2 * E, '# m062x/def2tzvp', chain(turn), nbf=99)
        p = qp.load(self.dir)
        g, = p.sets
        self.assertEqual((g.type, g.level, g.checks), ('conformers', 'M06-2X/def2-TZVP//B3LYP/6-31G(d)', ['The mirror image of c3 is not in the set, so it is counted once instead of twice.']))
        self.assertEqual([(s.label, round(s.dE, 1)) for s in g.states], [('c2', 0), ('c3', 2.5)])
        self.assertEqual([(os.path.basename(l.file), l.why) for l in p.left], [('c1.log', 'same structure as c3'), ('c4.log', 'same structure as c2')])
        self.again(p)

    def test_the_optimisation_stays_when_another_temperature_is_asked_for(self):
        self.jobs('', '# opt freq b3lyp/6-31g(d)')
        self.jobs('_373.15K', '# freq b3lyp/6-31g(d) temperature=373.15', dG=.08, ts=.02, T=373.15)
        p = qp.load(self.dir, temperature=373.15)
        self.assertEqual((self.climb(p.sets[0]), p.left), ((['R', 'TS', 'P'], 373.15, 31.4), []))
        text = qp.compose(p).text()
        self.assertIn('Structures were optimised at the', text)
        self.assertIn('gave the Gibbs energies at 373.15 K and 1 atm.', text)

    def test_the_temperature_that_most_structures_have(self):
        self.jobs(names='R')
        self.jobs('_373K', dG=.08, ts=.02, T=373.15)
        p = qp.load(self.dir)
        self.assertEqual((self.climb(p.sets[0]), [os.path.basename(l.file) for l in p.left]), ((['R', 'TS', 'P'], 373.15, 31.4), ['R.log']))
        self.assertEqual(qp.view(p)['sets'][0]['temperatures'], [373.15])

    def test_a_folder_for_every_temperature(self):
        self.jobs(folder='298K')
        self.jobs(folder='373K', dG=.08, ts=.02, T=373.15)
        p = qp.load(self.dir)
        self.assertEqual(([(g.name, self.climb(g)) for g in p.sets], p.left), ([('298K', (['R', 'TS', 'P'], 298.15, 25.1)), ('373K', (['R', 'TS', 'P'], 373.15, 31.4))], []))

    def test_two_pressures(self):
        self.jobs('_1atm')
        self.jobs('_1354atm', dG=.107, P=1354.)
        p = qp.load(self.dir)
        self.assertEqual({(os.path.basename(l.file), l.why) for l in p.left}, {(x + '_1354atm.log', 'frequencies at 1354 atm, where 1 atm is used') for x in ('R', 'TS', 'P')})
        self.assertEqual(self.climb(p.sets[0])[1:], (298.15, 25.1))

    def test_several_temperatures_in_one_job(self):
        """ORCA and NWChem can work out the energies of one frequency job at several temperatures."""
        for name, start, end, G in (('orca6_freq.out', '--------------------------\nTHERMOCHEMISTRY AT ', '\nTimings for individual modules', ('-381.91114546', '-381.92500000')),
                                    ('nwchem7_freq.out', ' Temperature                      =   298.15K', '          -------------------------------------------------\n          NORMAL MODE EIGEN', ('   91.890 cal', '  101.890 cal'))):
            with gzip.open(os.path.join(DATA, name + '.gz'), 'rt', encoding='utf-8') as f:
                text = f.read()
            a = text.index(start)
            z = text.index(end, a)
            self.assertIn(G[0], text[a:z])
            with open(self.at('a.out'), 'w', encoding='utf-8') as f:
                f.write(text[:z] + '\n' + text[a:z].replace('298.15', '373.15').replace(*G) + text[z:])
            cold, warm = qp.read_jobs(self.at('a.out'))[0]
            self.assertEqual((float(cold.T), float(warm.T), cold.E, cold.place), (298.15, 373.15, warm.E, warm.place), name)
            self.assertEqual(cold.G, job(name).G)
            self.assertLess(warm.G, cold.G - .01)
            for T, G in ((None, cold.G), (373.15, warm.G)):
                p = qp.load(self.at('a.out'), **({'temperature': T} if T else {}))
                self.assertEqual((float(p.sets[0].states[0].value), p.left), (float(G), []), name)

    def test_an_earlier_optimisation_at_the_same_level(self):
        """Frequencies at another level do not make the structure one of that level."""
        for name, E, turn, _ in self.STATES:
            gau(self.at(name + '_opt.log'), E + .1, '# opt b3lyp/6-31g(d)', chain(turn))
        gau(self.at('TS_opt1.log'), -157.87, '# opt b3lyp/6-31g(d)', chain(110))
        self.jobs('_freq', '# freq b3lyp/def2tzvp', nbf=99)
        for level in ('', 'B3LYP/def2-TZVP//B3LYP/6-31G(d)'):
            p = qp.load({'folder': self.dir, 'level': level} if level else self.dir)
            self.assertEqual([(os.path.basename(l.file), l.why) for l in p.left], [('TS_opt1.log', 'TS is taken from TS_freq.log')])
            self.assertEqual([c for c in p.sets[0].checks if 'also optimised' in c], [])

    def test_pressure(self):
        self.jobs(P=1354.)
        p = qp.load(self.dir)
        self.assertIn('gave the Gibbs energies at 298.15 K and 1354 atm.', qp.compose(p).text())
        g = qp.load({'folder': self.dir, 'standard_state': '1 M'}).sets[0]
        self.assertAlmostEqual((g.states[0].value - p.sets[0].states[0].value) * 627.5095, .592484 * math.log(.0820574 * 298.15 / 1354), places=4)
        self.assertEqual([c for c in p.sets[0].checks if 'pressure' in c], [])
        self.jobs(names='TS', P=1.)
        self.assertIn('Frequency jobs use different pressures: 1 and 1354 atm.', qp.load(self.dir).sets[0].checks)

    def test_pressure_that_gibbs_energies_refer_to(self):
        for name, atoms, E in (('A', WATER, -76.4), ('B', WATER[:1] + WATER[2:], -75.7), ('AB', WATER + turned(WATER[:1] + WATER[2:], shift=(3., 0., 0.)), -152.12)):
            gau(self.at(name + '.log'), E, '# freq b3lyp/6-31g(d)', atoms, (100., 1500., 3000.), .02, .03, .0, P=24.5)
        g = qp.load({'folder': self.dir, 'states': ['A', 'B', {'label': 'A + B', 'sum': ['A', 'B']}, 'AB']}).sets[0]
        self.assertIn('The number of molecules changes along the reaction. Gibbs energies refer to 24.5 atm.', g.checks)

    def test_frequency_jobs_without_optimisations(self):
        self.jobs()
        text = qp.compose(qp.load(self.dir)).text()
        self.assertIn('Harmonic frequencies at the B3LYP/6-31G(d)', text)
        self.assertNotIn('same level', text)

    def test_frequencies_at_another_level_than_the_optimisations(self):
        for name, E, turn, _ in self.STATES:
            gau(self.at(name + '_opt.log'), E + .1, '# opt b3lyp/6-31g(d)', chain(turn))
        self.jobs('_freq', '# freq b3lyp/def2tzvp', nbf=99)
        p = qp.load(self.dir)
        text = re.sub(r'\d[\d,–]*(?= level| and|\.$)', '', qp.compose(p).text())
        self.assertEqual((p.sets[0].level, p.left), ('B3LYP/def2-TZVP//B3LYP/6-31G(d)', []))
        for part in (r'Structures were optimised at the B3LYP/6-31G\(d\)\S* level\.', r'Harmonic frequencies at the B3LYP/def2-TZVP\S* level gave', r'Electronic energies were calculated at the B3LYP/def2-TZVP\S* level on these structures\.'):
            self.assertRegex(text, part)
        self.assertEqual(qp.load({'folder': self.dir, 'level': 'B3LYP/def2-TZVP//B3LYP/6-31G(d)'}).sets[0].level, 'B3LYP/def2-TZVP//B3LYP/6-31G(d)')


class Json(Folder):
    def write(self, text):
        with open(self.at('in.json'), 'w', encoding='utf-8') as f:
            f.write(text)
        return self.at('in.json')

    def test_numbers_typed_in(self):
        p = qp.load(self.write('{"title": "x",\n "states": [\n  {"label": "R", "G": 0},\n  {"label": "TS", "G": 21.4},\n'
                               '  {"label": "P", "G": -3.2}]}'))
        s = p.sets[0]
        self.assertEqual([(x.label, round(x.dE, 6), x.value.src.line) for x in s.states], [('R', 0., 3), ('TS', 21.4, 4), ('P', -3.2, 5)])
        self.assertEqual((s.type, s.energy), ('reaction', 'G'))

    def test_hartree_when_the_numbers_are_absolute(self):
        p = qp.load(self.write('{"states": [{"label": "a", "E": -158.4581}, {"label": "b", "E": -158.4571}]}'))
        self.assertAlmostEqual(p.sets[0].states[1].dE, .6275, places=4)

    def test_states_named_and_ordered_by_hand(self):
        for n, turn in enumerate((180, 120, 60)):
            gau(self.at('d%d' % n, 'x.log'), -158. - n / 1e3, atoms=chain(turn))
        p = qp.load(self.write('{"folder": ".", "type": "reaction", "states": [{"label": "start", "files": "d2/*.log"}, {"label": "end", "files": ["d0/x.log"]}]}'))
        self.assertEqual([s.label for s in p.sets[0].states], ['start', 'end'])
        self.assertEqual([x.why for x in p.left], ['not in the list of states'])

    def test_sum_of_states(self):
        p = qp.load(self.write('{"states": [{"label": "A", "E": -76.4001}, {"label": "B", "E": -158.0002}, {"label": "A + B", "sum": ["A", "B"]},'
                               ' {"label": "AB", "E": -234.4103}], "reference": "A + B"}'))
        self.assertEqual([s.label for s in p.sets[0].states], ['A + B', 'AB'])
        self.assertAlmostEqual(p.sets[0].states[1].dE, -6.275, places=3)

    def test_relative_numbers_written_as_absolute_ones_are_caught(self):
        with self.assertRaises(qp.InputError) as e:
            qp.load(self.write('{"states": [{"label": "a", "G": -25.3012}, {"label": "b", "G": -30.1155}]}'))
        self.assertIn('"dG"', str(e.exception))
        self.assertIn('"numbers_in"', str(e.exception))

    def test_a_folder_without_outputs(self):
        for n, want in ((1, 'The one file in %s is neither a table nor an output of Gaussian, ORCA, NWChem, Psi4, QUICK or xTB.'), (2, 'None of the 2 files in %s is a table or an output of Gaussian, ORCA, NWChem, Psi4, QUICK or xTB.')):
            with open(self.at('%d.txt' % n), 'w', encoding='utf-8') as f:
                f.write('some notes')
            with self.assertRaises(qp.InputError) as e:
                qp.load(self.dir)
            self.assertEqual(str(e.exception), want % self.dir)
        gau(self.at('a.log'), -76.4, end=False)
        with self.assertRaises(qp.InputError) as e:
            qp.load(self.dir)
        self.assertEqual(str(e.exception), 'No finished calculation found in %s. Left out: a.log (stops before the end of the calculation)' % self.dir)

    def test_mistakes_are_explained(self):
        for text, hint in (('{"titel": "x", "folder": "."}', 'title'), ('{"folder": "nowhere"}', 'nowhere'), ('{"folder": ".",}', 'line 1'),
                           ('{"states": [{"label": "R", "Gibbs": 3}]}', 'Gibbs')):
            with self.assertRaises(qp.InputError) as e:
                qp.load(self.write(text))
            self.assertIn(hint, str(e.exception))

    def test_short_form(self):
        p = qp.load(self.write('{"energy": "G",\n "states": {"R": 0,\n  "TS 1": 20.5,\n  "P": -4.2}}'))
        self.assertEqual([(x.label, round(x.dE, 6), x.value.src.line) for x in p.sets[0].states], [('R', 0., 2), ('TS 1', 20.5, 3), ('P', -4.2, 4)])
        with self.assertRaises(qp.InputError) as e:
            qp.load(self.write('{"states": {"R": 0, "P": -4.2}}'))
        self.assertIn('"energy"', str(e.exception))
        for n, turn in enumerate((180, 120, 60)):
            gau(self.at('d%d.log' % n), -158. - n / 1e3, atoms=chain(turn))
        p = qp.load(self.write('{"sets": {"one": {"states": {"R": "d0.log", "P": "d1.log"}}, "two": {"states": {"R": "d0.log", "P": {"files": "d2.log"}}}}}'))
        self.assertEqual([(g.name, [x.label for x in g.states]) for g in p.sets], [('one', ['R', 'P']), ('two', ['R', 'P'])])

    def test_unit_of_the_numbers_and_unit_of_the_paper(self):
        states = {'R': 0, 'TS': 50, 'P': -4.184}
        for spec, options, unit, want in (
                ({'unit': 'kJ/mol', 'energy': 'G', 'states': states}, {}, 'kJ/mol', 50),
                ({'unit': 'kJ/mol', 'energy': 'G', 'sets': [{'name': 'a', 'states': states}]}, {}, 'kJ/mol', 50),
                ({'unit': 'kcal/mol', 'numbers_in': 'kJ/mol', 'energy': 'G', 'states': states}, {}, 'kcal/mol', 50 / 4.184),
                ({'unit': 'kJ/mol', 'energy': 'G', 'states': states}, {'unit': 'kcal/mol'}, 'kcal/mol', 50 / 4.184),       # an option asks for another unit
                ({'energy': 'G', 'sets': [{'unit': 'kJ/mol', 'states': states}]}, {'unit': 'kcal/mol'}, 'kcal/mol', 50 / 4.184)):
            with self.subTest(spec=spec, options=options):
                p = qp.load(spec, **options)
                self.assertEqual(p.sets[0].unit, unit)
                self.assertAlmostEqual(p.sets[0].states[1].dE, want, places=3)
                again = qp.load(json.loads(qp.as_input(p, '.')))
                self.assertAlmostEqual(again.sets[0].states[1].dE, want, places=3)
                self.assertAlmostEqual(qp.load(json.loads(qp.as_input(p, '.')), unit='eV').sets[0].states[1].dE, 50 / 96.485, places=3)

    def test_options_win_over_what_the_file_says(self):
        p = qp.load({'sets': [{'name': 'a', 'unit': 'eV', 'reference': 'R', 'states': [{'label': 'R', 'G': 0}, {'label': 'P', 'G': 1}]},
                              {'name': 'b', 'states': [{'label': 'X', 'G': 0}, {'label': 'Y', 'G': 1}]}]}, reference='P', type='reaction')
        self.assertEqual([(g.type, g.reference) for g in p.sets], [('reaction', 'P'), ('reaction', 'X')])
        with self.assertRaises(qp.InputError) as e:
            qp.load({'energy': 'G', 'states': {'R': 0, 'P': 1}}, reference='Q')
        self.assertIn('"Q"', str(e.exception))
        self.assertEqual(qp.load({'states': {'R': 0, 'P': 1}}, energy='H').sets[0].energy, 'H')

    def test_values_that_can_be_understood(self):
        p = qp.load({'states': [{'label': 1, 'G': '0', 'H': None}, {'label': 'P', 'G': '−4.2'}], 'title': 5, 'authors': ['A. One', 'B. Two'], 'discussion': ['a', 'b'],
                     'temperature': '310', 'reference': 1, 'affiliation': None})
        self.assertEqual([(x.label, x.dE) for x in p.sets[0].states], [('1', 0.), ('P', -4.2)])
        self.assertEqual((p.spec['title'], p.spec['authors'], p.spec['discussion'], p.sets[0].T), ('5', 'A. One, B. Two', 'a\n\nb', 310.))
        self.assertNotIn('affiliation', p.spec)
        p = qp.load({'states': {'R': 0, 'TS': 20.5}, 'type': 'Reaction', 'energy': 'g', 'unit': 'kcal', 'standard_state': '1m'})
        self.assertEqual((p.sets[0].type, p.sets[0].energy, p.sets[0].unit, p.sets[0].standard_state), ('reaction', 'G', 'kcal/mol', '1 M'))
        self.assertEqual(qp.load({'states': {'R': 0, 'TS': 20.5}, 'energy': 'G', 'unit': 'kJ/mol'}).sets[0].unit, 'kJ/mol')

    def test_values_of_the_wrong_kind_are_named(self):
        R, P = {'label': 'R', 'G': 0}, {'label': 'P', 'G': -4.2}
        def states(**k):
            return {'states': [R, dict(P, **k)]}
        for spec, words in (
                (states(G='x'), '"G" number'), (states(G=True), '"G" number'), (states(G=[1, 2]), '"G" number'), (states(G=float('nan')), '"G" number'),
                (states(degeneracy=0), '"degeneracy" above'), (states(ts='yes'), '"ts" true'), (states(files=5), '"files" string'), (states(label=''), 'empty label'),
                (states(label={}), '"label" string'), (dict(states(), title={}), '"title" string'), (dict(states(), temperature='warm'), '"temperature" number'),
                (dict(states(), unit='pound'), '"unit" kJ/mol'), (dict(states(), energy='F'), '"energy" E0'), (dict(states(), type='x'), '"type" conformers'),
                (dict(states(), temperature=-5), '"temperature" above'), (dict(states(), files=5), '"files" string'), (dict(states(), exclude=[1]), '"exclude" string'),
                (dict(states(), quasi_harmonic='yes'), '"quasi_harmonic" true'), (dict(states(), left_out=['a']), '"left_out" object'), (dict(states(), folder=[]), '"folder" string'),
                ({'states': 'R'}, '"states" list'), ({'states': [5]}, 'state object'), ({'sets': [1]}, 'set object'), ({'sets': 'a'}, '"sets" list'), ({'states': []}, 'Nothing to read'),
                ([1, 2], 'input object'), (None, 'input object')):
            with self.subTest(spec=spec), self.assertRaises(qp.InputError) as e:
                qp.load(spec)
            for word in words.split():
                self.assertIn(word, str(e.exception))

    def test_any_unicode_encoding(self):
        text = json.dumps({'title': 'Größe', 'states': [{'label': 'R', 'G': 0}, {'label': 'P', 'G': -4}]}, ensure_ascii=False)
        for code in ('utf-8', 'utf-8-sig', 'utf-16', 'utf-16-le'):
            with open(self.at('in.json'), 'wb') as f:
                f.write(text.encode(code))
            self.assertEqual(qp.load(self.at('in.json')).spec['title'], 'Größe', code)
        with open(self.at('in.json'), 'wb') as f:
            f.write(text.encode('latin-1'))
        with self.assertRaises(qp.InputError) as e:
            qp.load(self.at('in.json'))
        self.assertIn('UTF-8', str(e.exception))

    def two_reactions(self):
        """Two folders with the same names and other energies."""
        for folder, high in (('one', .030), ('two', .020)):
            for k, (name, E) in enumerate((('R', -76.4), ('TS', -76.4 + high), ('P', -76.41))):
                gau(self.at(folder, name + '.log'), E, '# opt freq b3lyp/6-31g(d)' if name != 'TS' else '# opt=ts freq b3lyp/6-31g(d)', stretch(WATER, .2 * k + 5 * (high - .02)),
                    (-800. if name == 'TS' else 1600., 3600., 3700.), .02, .024, .003)

    def heights(self, p):
        return [[(s.label, round(s.dE, 2)) for s in g.states] for g in p.sets]

    def test_reactions_with_the_same_names_keep_their_own_files(self):
        self.two_reactions()
        p = qp.load(self.dir)
        want = [[('R', 0.), ('TS', 18.83), ('P', -6.28)], [('R', 0.), ('TS', 12.55), ('P', -6.28)]]
        self.assertEqual(self.heights(p), want)
        again = qp.load(json.loads(qp.as_input(p, self.dir)))
        self.assertEqual(self.heights(again), want)
        self.assertEqual([[os.path.relpath(j.file, self.dir) for s in g.states for j in s.jobs] for g in again.sets],
                         [[os.path.join(x, y + '.log') for y in ('R', 'TS', 'P')] for x in ('one', 'two')])

    def test_one_state_in_two_sets(self):
        self.two_reactions()
        p = qp.load({'folder': self.at('one'), 'sets': [{'name': 'a', 'states': ['R', 'TS', 'P']}, {'name': 'b', 'states': ['TS', 'P'], 'unit': 'kJ/mol', 'energy': 'E'}]})
        self.assertEqual(self.heights(p), [[('R', 0.), ('TS', 18.83), ('P', -6.28)], [('TS', 0.), ('P', -105.02)]])
        self.assertEqual([s.value.how or 'read' for s in p.sets[0].states], [s.value.how or 'read' for s in qp.load(self.at('one')).sets[0].states])

    def test_a_name_that_fits_two_states(self):
        self.two_reactions()
        with self.assertRaises(qp.InputError) as e:
            qp.load({'folder': self.dir, 'states': ['R', 'TS', 'P']})
        self.assertEqual(str(e.exception), 'Several states are called "R" (one/R.log, two/R.log). Say which one with "files".')

    def test_numbers_typed_into_one_set_take_no_files_from_another(self):
        self.two_reactions()
        p = qp.load({'folder': self.dir, 'energy': 'G', 'sets': [
            {'name': 'read', 'states': [{'label': x, 'files': 'one/%s.log' % x} for x in ('R', 'TS')]}, {'name': 'typed', 'states': [{'label': 'R', 'G': 0}, {'label': 'TS', 'G': 21.5}]}]})
        self.assertEqual(self.heights(p), [[('R', 0.), ('TS', 18.83)], [('R', 0.), ('TS', 21.5)]])
        self.assertEqual([len(s.jobs) for g in p.sets for s in g.states], [1, 1, 0, 0])

    def test_a_name_whose_files_were_left_out(self):
        self.two_reactions()
        gau(self.at('one', 'TS2.log'), -76.3, end=False)
        gau(self.at('one', 'R2.log'), -76.4, '# opt freq b3lyp/6-31g(d)', stretch(WATER, .05), (1600., 3600., 3700.), .02, .024, .003)
        gau(self.at('one', 'IM', 'opt.log'), -76.3, end=False)
        for name, why in (('TS2', 'TS2.log: stops before the end of the calculation'), ('R2', 'R2.log: same structure as R'), ('IM', 'IM/opt.log: stops before the end of the calculation')):
            with self.assertRaises(qp.InputError) as e:
                qp.load({'folder': self.at('one'), 'states': ['R', name, 'P']})
            self.assertEqual(str(e.exception), 'No state is called "%s" (%s). Found: P, R and TS' % (name, why))
        with self.assertRaises(qp.InputError) as e:
            qp.load({'folder': self.at('one'), 'states': ['R', 'nothing']})
        self.assertEqual(str(e.exception), 'No state is called "nothing". Found: P, R and TS')

    def test_names_next_to_states_with_files(self):
        self.two_reactions()
        gau(self.at('two', 'better.log'), -76.375, '# opt=ts freq b3lyp/6-31g(d)', stretch(WATER, .3), (-900., 3600., 3700.), .02, .024, .003)
        p = qp.load({'folder': self.at('two'), 'states': ['R', {'label': 'TS', 'files': 'better.log'}, 'P']})
        self.assertEqual(self.heights(p), [[('R', 0.), ('TS', 15.69), ('P', -6.28)]])
        self.assertEqual([(os.path.basename(x.file), x.why) for x in p.left], [('TS.log', 'not in the list of states')])

    def test_a_file_left_out_is_listed_once(self):
        with open(self.at('two.log'), 'w', encoding='utf-8') as f:
            for name, atoms in (('a', WATER), ('b', stretch(WATER, .3))):
                gau(self.at('x.txt'), -76.4, '# opt b3lyp/6-31g(d)', atoms)
                with open(self.at('x.txt'), encoding='utf-8') as g:
                    f.write(g.read())
        os.remove(self.at('x.txt'))
        gau(self.at('R.log'), -76.4, atoms=stretch(WATER, .6))
        for spec in ({'folder': self.dir, 'states': ['R']}, {'folder': self.dir, 'states': [{'label': 'R', 'files': 'R.log'}]}):
            self.assertEqual([(os.path.basename(x.file), x.why) for x in qp.load(spec).left], [('two.log', 'not in the list of states')])

    def test_a_sum_is_not_the_file_of_that_name(self):
        for name, E, atoms in (('A', -76.4, WATER), ('B', -158., chain(180)), ('AB', -234.5, WATER + turned(chain(60), shift=(0, 0, 3.))), ('C', -234.45, WATER + turned(chain(60), shift=(0, 0, 3.3)))):
            gau(self.at(name + '.log'), E, atoms=atoms)
        p = qp.load({'folder': self.dir, 'type': 'reaction', 'states': ['A', 'B', {'label': 'AB', 'sum': ['A', 'B']}, 'C']})
        self.assertEqual([(s.label, len(s.jobs), round(s.value, 6)) for s in p.sets[0].states], [('AB', 0, -234.4), ('C', 1, -234.45)])
        self.assertEqual([(os.path.basename(x.file), x.why) for x in p.left], [('AB.log', 'not in the list of states')])
        for more in ({'files': 'AB.log'}, {'E': -234.5}):
            with self.assertRaises(qp.InputError) as e:
                qp.load({'folder': self.dir, 'type': 'reaction', 'states': ['A', 'B', dict({'label': 'AB', 'sum': ['A', 'B']}, **more), 'C']})
            self.assertEqual(str(e.exception), 'AB: "sum" and "%s" cannot stand together.' % list(more)[0])


class Typed(Folder):
    """Numbers typed into the input, alone and next to outputs."""

    def setUp(self):
        super().setUp()
        for name, turn, G in (('R', 180, 0), ('TS', 120, 20), ('P', 60, -5)):
            ts = name == 'TS'
            gau(self.at(name + '.log'), -158 + G / 627.5095, '# opt=(ts,calcfc) freq b3lyp/6-31g(d)' if ts else '# opt freq b3lyp/6-31g(d)', chain(turn),
                (-500. if ts else 100., 300., 3000.), .02, .03, .01)

    def load(self, *states, **k):
        """A set of states, each {label: numbers} or {label: None} for its file."""
        rows = [dict({'label': a}, **({'files': a + '.log'} if v is None else v)) for x in states for a, v in x.items()]
        return qp.load(dict({'folder': self.dir, 'states': rows}, **k))

    def heights(self, p, n=0):
        return [round(s.dE, 2) for s in p.sets[n].states]

    def test_a_number_never_takes_the_output_of_that_name(self):
        p = qp.load({'folder': self.dir, 'energy': 'G', 'sets': [{'name': 'this work', 'states': ['R', 'TS', 'P']}, {'name': 'literature', 'states': {'R': 0, 'TS': 47.5, 'P': 14.9}}]})
        self.assertEqual((self.heights(p), self.heights(p, 1)), ([0, 20, -5], [0, 47.5, 14.9]))
        self.assertEqual([len(s.jobs) for s in p.sets[1].states], [0, 0, 0])
        p = qp.load({'folder': self.dir, 'energy': 'G', 'states': {'R': 0, 'TS': 47.5, 'P': 14.9}})
        self.assertEqual((self.heights(p), sorted({x.why for x in p.left})), ([0, 47.5, 14.9], ['not in the list of states']))

    def test_a_number_replaces_the_one_of_the_files(self):
        """The files still give the structure."""
        p = self.load({'R': None}, {'TS': {'files': 'TS.log', 'dG': 47.5}}, {'P': None})
        self.assertEqual(self.heights(p), [0, 47.5, -5])
        ts = p.sets[0].states[1]
        self.assertEqual((len(ts.atoms), ts.dE.src.text), (len(chain(0)), '"dG": 47.5'))
        d = qp.compose(p)
        self.assertIn('The Gibbs energy of TS was entered by hand.', d.text())
        rows = [r for r in qp.numbers(p) if r[1] == 'TS' and r[7] == '"dG": 47.5']
        self.assertEqual([r[2:5] for r in rows], [['dG', '47.5', 'kcal/mol'], ['ΔG', '47.5', 'kcal/mol']])
        self.assertNotIn('G corr.', [r[2] for r in qp.numbers(p) if r[1] == 'TS'])
        p = self.load({'R': {'files': 'R.log', 'dG': 0}}, {'TS': {'files': 'TS.log', 'dG': 47.5}}, {'P': None})
        self.assertEqual(self.heights(p), [0, 47.5, -5])
        p = self.load({'R': {'files': 'R.log', 'G': 1.5}}, {'TS': {'files': 'TS.log', 'G': 47.5}}, {'P': None})          # their zero is somewhere else
        self.assertEqual(self.heights(p), [0, 46, -5])
        p = self.load({'R': {'files': 'R.log', 'E': 0}}, {'TS': {'files': 'TS.log', 'E': 30}}, {'P': {'files': 'P.log', 'E': -8}}, energy='E')
        self.assertEqual(self.heights(p), [0, 30, -8])
        self.assertIn('The electronic energies of R, TS and P were entered by hand.', qp.compose(p).text())

    def test_a_relative_number_counts_from_the_reference(self):
        for number in ({'dG': 47.5}, {'G': 47.5}, {'dG': '198.74 kJ/mol'}):
            p = self.load({'R': None}, {'TS2': number}, {'P': None})
            self.assertEqual((self.heights(p), p.sets[0].energy), ([0, 47.5, -5], 'G'))
            again = qp.load(json.loads(qp.as_input(p, self.dir)), unit='kJ/mol')
            self.assertEqual(self.heights(again), [0, 198.74, -20.92])
        self.assertEqual(self.heights(self.load({'R': None}, {'TS2': {'dG': 47.5}}, {'P': None}, reference='P')), [5, 47.5, 0])
        p = self.load({'R': None}, {'TS2': {'dE': 30}}, {'P': None})
        self.assertEqual((self.heights(p), p.sets[0].energy), ([0, 30, -5], 'E'))
        p = self.load({'R': None}, {'TS2': {'G': -157.9}}, {'P': None}, numbers_in='hartree')            # an absolute one
        self.assertEqual(self.heights(p), [0, 56.48, -5])
        self.assertEqual(self.heights(self.load({'R': None}, {'TS2': {'G': -157.90001}}, {'P': None})), [0, 56.47, -5])

    def test_a_relative_number_needs_a_reference_with_an_energy(self):
        for states in (({'R': {'dG': 0}}, {'TS': None}, {'P': None}), ({'R': {'G': 0}}, {'TS': None}, {'P': {'G': -5}})):
            with self.assertRaises(qp.InputError) as e:
                self.load(*states)
            self.assertEqual(str(e.exception), 'R has a relative number and TS a total energy. Give R its "files" too, or give every state a number.')

    def test_a_state_with_a_number_does_not_decide_about_the_level(self):
        for name in 'RP':
            gau(self.at(name + '_sp.log'), -157.7, '# m062x/def2tzvp', chain(180 if name == 'R' else 60), label='RM062X', nbf=90)
        p = self.load({'R': {'files': 'R*.log'}}, {'TS': {'files': 'TS.log', 'dG': 25}}, {'P': {'files': 'P*.log'}})
        self.assertEqual((self.heights(p), p.sets[0].level), ([0, 25, 0], 'M06-2X/def2-TZVP//B3LYP/6-31G(d)'))
        p = self.load({'R': {'files': 'R*.log'}}, {'TS': {'files': 'TS.log'}}, {'P': {'files': 'P*.log'}})
        self.assertEqual((self.heights(p), p.sets[0].level), ([0, 20, -5], 'B3LYP/6-31G(d)'))

    def test_unit_of_negative_numbers(self):
        """Total energies in hartree have many decimals; the unit that is given is always obeyed."""
        for states, k, want, unit, doubt in (
                ({'top': -.45, 'bridge': -.62, 'hollow': -.71}, {'unit': 'eV'}, [.26, .09, 0], 'eV', False),
                ({'IS': -345.12, 'TS': -344.62, 'FS': -345.3}, {'unit': 'eV', 'numbers_in': 'eV'}, [0, .5, -.18], 'eV', False),
                ({'IS': -345.123456, 'TS': -344.623456, 'FS': -345.303456}, {'unit': 'eV', 'numbers_in': 'eV'}, [0, .5, -.18], 'eV', False),
                ({'R': -93.123456, 'TS': -93.091234, 'P': -93.13}, {}, [0, 20.22, -4.11], 'hartree', False),
                ({'R': 0, 'TS': .0321, 'P': -.002}, {'numbers_in': 'Hartree'}, [0, 20.14, -1.26], 'hartree', False),
                ({'R': 0, 'TS': .0321, 'P': -.002}, {'numbers_in': 'a.u.'}, [0, 20.14, -1.26], 'hartree', False),
                ({'R': -25.3, 'P': -30.1}, {}, [0, -4.8], 'kcal/mol', False),
                ({'R': -1.2345, 'P': -1.5345}, {}, [0, -.3], 'kcal/mol', True),
                ({'R': -158.458, 'P': -158.468}, {}, [0, -.01], 'kcal/mol', True),
                ({'R': -158.458, 'P': -158.468}, {'numbers_in': 'hartree'}, [0, -6.28], 'hartree', False),
                ({'R': -40.5123, 'P': -39.7123}, {'numbers_in': 'hartree'}, [0, 502.01], 'hartree', False)):
            with self.subTest(states=states, k=k):
                p = qp.load(dict({'energy': 'G', 'states': states}, **k))
                self.assertEqual(self.heights(p), want)
                self.assertEqual(any('"numbers_in": "hartree"' in c for c in p.sets[0].checks), doubt)
                spec = json.loads(qp.as_input(p, '.'))
                self.assertEqual(spec['sets'][0]['numbers_in'], unit)
                self.assertEqual(self.heights(qp.load(spec)), want)
                spec['sets'][0]['unit'] = 'meV'                         # as the window changes it
                a = qp.load(spec).sets[0].states[0].value - p.sets[0].states[0].value
                self.assertAlmostEqual(a, 0, places=12)

    def test_total_energies_next_to_relative_numbers(self):
        """Each kind of energy has its own unit, also after the unit of the paper has changed."""
        p = qp.load({'energy': 'G', 'states': [{'label': 'R', 'E': -158.123456, 'dG': 0}, {'label': 'TS', 'E': -158.101234, 'dG': 15.2}]})
        for q, f in ((p, 1), (qp.load(json.loads(qp.as_input(p, '.'))), 1), (qp.load(json.loads(qp.as_input(p, '.')), unit='kJ/mol'), 4.184)):
            g = q.sets[0]
            self.assertEqual([round(qp.relative(g, g.states[1], a), 1) for a in qp.columns(g)], [round(13.944 * f, 1), round(15.2 * f, 1)])
            f = json.loads(qp.as_input(q, '.'))['sets'][0]
            self.assertEqual((f['numbers_in'], f['states'][1]), ('kcal/mol', {'label': 'TS', 'E': '-158.101234 hartree', 'dG': 15.2}))

    def test_a_number_with_a_unit_of_its_own(self):
        p = qp.load({'states': [{'label': 'R', 'G': 0}, {'label': 'TS', 'G': '88.3 kJ/mol'}, {'label': 'P', 'G': '−0.2 eV'}]})
        self.assertEqual(self.heights(p), [0, 21.1, -4.61])
        for text in ('88.3kJ', '88.3 kJ/mole', '88.3 kJ mol-1', '88.3 kj·mol⁻¹', '.0336316 a.u.'):
            self.assertEqual(self.heights(qp.load({'states': [{'label': 'R', 'G': 0}, {'label': 'TS', 'G': text}]})), [0, 21.1], text)
        for text in ('88.3 cm', '88.3 kJ/g', '8 8', 'twenty'):
            with self.assertRaises(qp.InputError) as e:
                qp.load({'states': [{'label': 'R', 'G': 0}, {'label': 'TS', 'G': text}]})
            self.assertIn('"G" must be a number', str(e.exception))


class Geometry(unittest.TestCase):
    def test_superposition(self):
        a, b = chain(60), turned(chain(60), 1.1)
        d, r = qp.fit(a, b)
        self.assertAlmostEqual(d, 0, places=6)
        back = [tuple(sum(r[i][k] * v[k] for k in range(3)) for i in range(3)) for v in qp.centred(b)]
        self.assertTrue(all(abs(x - y) < 1e-6 for u, v in zip(qp.centred(a), back) for x, y in zip(u, v)))

    def test_shape_ignores_numbering_and_tells_mirror_images_apart(self):
        a = [(qp.ELEMENTS[z], x, y, w) for z, x, y, w in chain(60)]
        b = [(qp.ELEMENTS[z], x, y, w) for z, x, y, w in turned(mirror(chain(60)))[::-1]]
        self.assertFalse(qp.same_shape(a, b))
        self.assertTrue(qp.same_shape(a, b, flip=True))
        self.assertTrue(qp.same_shape(a, a[::-1]))


class Figures(Folder):
    def draw(self, spec):
        p = qp.load(spec)
        figures = qp.figures(p.sets[0])
        for f in figures:
            ET.fromstring(f.svg)
        return {f.kind: f for f in figures}

    def test_profile_shows_every_state_and_value(self):
        f = self.draw({'states': [{'label': 'R', 'G': 0}, {'label': 'TS1', 'G': 16.61}, {'label': 'P', 'G': -2.88}]})['profile']
        for word in ('>R<', '>TS1<', '>P<', '>16.6<', '>−2.9<', 'Δ', 'kcal/mol'):
            self.assertIn(word, f.svg)

    def test_pathways_get_a_legend(self):
        f = self.draw({'states': [{'label': x, 'G': y} for x, y in (('R', 0), ('endo-TS', 20.1), ('exo-TS', 22.3), ('endo-P', -10.), ('exo-P', -12.))]})['profile']
        self.assertIn('>endo<', f.svg)
        self.assertIn('>exo<', f.svg)

    def test_pathways_share_columns_and_lines(self):
        f = self.draw({'energy': 'G', 'states': {'R': 0, 'TS1a': 21.3, 'TS1b': 23.9, 'IM': 4.4, 'TS2': 14.1, 'P': -9.2}})['profile'].svg
        x = {m[1]: m[0] for m in re.findall(r'<text x="([\d.]+)"[^>]*>(?:<tspan[^>]*>)?([^<]+)<', f)}
        self.assertEqual(x['21.3'], x['23.9'])                       # competing transition states stand above each other
        self.assertEqual([f.count(c) for c in qp.SOFT[:2]], [2, 2])  # lines in colour: only where the two ways differ
        self.assertNotIn('>TS1a<', f)
        f = self.draw({'energy': 'G', 'states': {'R': 0, 'TS1': 17.1, 'IM1': 5.2, 'TS2': 13., 'cat-TS1': 11.4, 'P': -6.}})['profile'].svg
        x = {m[1]: m[0] for m in re.findall(r'<text x="([\d.]+)"[^>]*>(?:<tspan[^>]*>)?([^<]+)<', f)}
        self.assertEqual(x['17.1'], x['11.4'])
        self.assertEqual(sorted((x[w] for w in ('R', 'TS1', 'IM1', 'TS2', 'P')), key=float), [x[w] for w in ('R', 'TS1', 'IM1', 'TS2', 'P')])

    def test_three_competing_states_get_a_column_each(self):
        f = self.draw({'energy': 'G', 'states': {'R': 0, 'TS-a': 21.0, 'TS-b': 21.9, 'TS-c': 22.4, 'P': -5}})['profile'].svg
        x = {m[1]: float(m[0]) for m in re.findall(r'<text x="([\d.]+)"[^>]*>(?:<tspan[^>]*>)?([^<]+)<', f)}
        self.assertEqual(sorted((x[w] for w in ('R', 'TS-a', 'TS-b', 'TS-c', 'P'))), [x[w] for w in ('R', 'TS-a', 'TS-b', 'TS-c', 'P')])
        self.assertEqual((x['21.0'], x['21.9'], x['22.4']), (x['TS-a'], x['TS-b'], x['TS-c']))
        self.assertGreater(min(x['TS-b'] - x['TS-a'], x['TS-c'] - x['TS-b']), 25)
        self.assertEqual([f.count(c) for c in qp.SOFT], [2, 2, 2])
        self.assertNotIn('>a<', f)                                    # the names at the levels say it, so no legend

    def test_lines_do_not_run_through_the_names(self):
        f = self.draw({'energy': 'G', 'states': {'R': 0, 'TS1-a': 21, 'IM-a': 7, 'TS1-b': 26, 'IM-b': 9, 'TS1-c': 17, 'IM-c': 2, 'P': -5}})['profile'].svg
        order = [m[0] or m[1] for m in re.findall(r'<(rect)|<line[^>]*stroke="(#[\da-f]+)"', f)]
        first, last = order.index('rect'), len(order) - order[::-1].index('rect') - 1
        self.assertEqual(order.count('rect'), 8)                      # white behind every name, over the lines and under the levels
        self.assertFalse(set(order[:first]) & set(qp.SERIES))
        self.assertFalse(set(order[last:]) & set(qp.SOFT))
        self.assertNotIn('<rect', self.draw({'energy': 'G', 'states': {'R': 0, 'TS': 21, 'P': -5}})['profile'].svg)

    def test_more_pathways_than_colours(self):
        for extra in ({'TS': 25.}, {}):
            f = self.draw({'energy': 'G', 'states': dict({'R': 0, 'TS-RR': 21.0, 'TS-RS': 22.4, 'TS-SR': 23.1, 'TS-SS': 21.9, 'P': -5}, **extra)})['profile'].svg
            joined = re.findall(r'<line x1="([\d.]+)" y1="([\d.]+)" x2="([\d.]+)" y2="([\d.]+)" stroke="%s"' % qp.HAIR, f)
            n = 4 + len(extra)
            self.assertEqual([len(joined), len({j[:2] for j in joined}), len({j[2:] for j in joined})], [2 * n, n + 1, n + 1])      # each from R and each to P, none to another
            self.assertFalse(any(c in f for c in qp.SERIES + qp.SOFT))
            for w in ('TS-RR', 'TS-RS', 'TS-SR', 'TS-SS'):
                self.assertIn('>%s<' % w, f)

    def test_conformers_spectrum_and_structures(self):
        for name, E, turn in (('a', -158., 180), ('b', -157.999, 60)):
            gau(self.at(name + '.log'), E, '# opt freq b3lyp/6-31g(d)', chain(turn), ZPE=.13, dH=.14, dG=.1, freqs=(300., 1500., 3000.))
        got = self.draw({'folder': self.dir})
        self.assertEqual(sorted(got), ['conformers', 'spectrum', 'structures'])
        self.assertIn('Population', got['conformers'].svg)

    def test_no_text_is_cut_at_the_edge(self):
        for name, E, turn in (('a', -158., 180), ('b', -157.999, 60)):
            gau(self.at(name + '.log'), E, '# opt freq b3lyp/6-31g(d)', chain(turn), ZPE=.13, dH=.14, dG=.1, freqs=(300., 1500., 3000.))
        for spec in ({'folder': self.dir}, {'energy': 'G', 'states': {'a very long name of a reactant': 0, 'TS': 121.4, 'a very long name of a product': -105.2}}):
            for kind, f in self.draw(spec).items():
                edge = float(re.search(r'viewBox="0 0 ([\d.]+)', f.svg)[1])
                for x, size, anchor, s in re.findall(r'<text x="([-\d.]+)" y="[-\d.]+" font-size="([\d.]+)" text-anchor="(\w+)"(?! transform)[^>]*>(.*?)</text>', f.svg):
                    w = qp.text_width(re.sub('<[^>]+>', '', s), float(size))
                    left = float(x) - {'start': 0, 'middle': w / 2, 'end': w}[anchor]
                    self.assertTrue(left > 1 and left + w < edge - 1, (kind, s, left, left + w, edge))

    def test_the_molecules_of_a_sum_are_drawn_next_to_each_other(self):
        gau(self.at('water.log'), -76.4, atoms=WATER)
        gau(self.at('butane.log'), -158.0, atoms=chain(180))
        gau(self.at('TS.log'), -234.3, atoms=WATER + turned(chain(180), shift=(0, 0, 4.)))
        gau(self.at('product.log'), -234.5, atoms=WATER + turned(chain(60), shift=(0, 0, 3.)))
        picture = self.draw(self.dir)['structures'].svg
        for label in ('>butane + water<', '>TS<', '>product<'):
            self.assertIn(label, picture)
        balls = [tuple(map(float, m)) for m in re.findall(r'<circle cx="([-\d.]+)" cy="([-\d.]+)" r="([\d.]+)"', picture)]
        self.assertEqual(len(balls), 3 * 9)
        first = [b for b in balls if b[0] < 160]                     # the first of three drawings
        self.assertEqual(len(first), 9)
        sides = [sorted((sum(b[k] + b[2] < cut for b in first), sum(b[k] - b[2] > cut for b in first))) for k in (0, 1) for cut in range(0, 160, 2)]
        self.assertIn([3, 6], sides)                                 # a straight line parts one molecule from the other

    def ring(self, name, E, d, order=range(6), route='# opt b3lyp/6-31g(d)'):
        """Four carbons whose ends are d apart, with a hydrogen on each end."""
        x = (1.53 - d) / 2
        atoms = [(6, x, 1.5, 0.), (6, 0., 0., 0.), (6, 1.53, 0., 0.), (6, 1.53 - x, 1.5, 0.), (1, x, 2.59, 0.), (1, 1.53 - x, 2.59, 0.)]
        gau(self.at(name + '.log'), E, route, [atoms[k] for k in order])

    def dashed(self):
        """Lengths written at the dashed bonds, and how many of them there are."""
        picture = self.draw(self.dir)['structures'].svg
        return picture.count('stroke-dasharray'), sorted(re.findall(r'font-size="6.5" text-anchor="\w+">([\d.]+)<', picture))

    def test_bonds_being_formed_are_dashed(self):
        self.ring('R', -156., 3.1)
        self.ring('TS', -155.9, 2.3, route='# opt=(ts,calcfc) b3lyp/6-31g(d)')
        self.ring('P', -156.1, 1.55)
        self.assertEqual(self.dashed(), (1, ['2.30']))
        os.remove(self.at('R.log'))
        self.assertEqual(self.dashed(), (1, ['2.30']))

    def test_other_atom_numbers_give_no_false_bonds(self):
        self.ring('R', -156., 3.1)
        self.ring('TS', -155.9, 2.3, route='# opt=(ts,calcfc) b3lyp/6-31g(d)')
        for order in ((0, 2, 1, 3, 4, 5), (0, 1, 2, 3, 5, 4), (1, 0, 2, 3, 4, 5), (2, 3, 0, 1, 4, 5)):
            self.ring('P', -156.1, 1.55, order)
            count, lengths = self.dashed()
            self.assertIn((count, lengths), ((0, []), (1, ['2.30'])), order)

    def test_dashed_bonds_belong_to_their_own_step(self):
        def three(a, b, c):                                          # F, H, Cl, H, F on a line
            x = [0., a, a + b, a + b + c, a + b + c + .95]
            return [(z, v, 0., 0.) for z, v in zip((9, 1, 17, 1, 9), x)]
        gau(self.at('R.log'), -560., atoms=three(1.9, 1.3, 2.1))
        gau(self.at('TS1.log'), -559.9, '# opt=(ts,calcfc) b3lyp/6-31g(d)', three(1.3, 1.55, 2.1))
        gau(self.at('IM.log'), -560.1, atoms=three(.95, 2.2, 2.1))
        gau(self.at('TS2.log'), -559.8, '# opt=(ts,calcfc) b3lyp/6-31g(d)', three(.95, 2.2, 1.6))
        gau(self.at('P.log'), -560.2, atoms=three(.95, 2.2, 1.3))
        count, lengths = self.dashed()
        self.assertEqual(lengths, ['1.30', '1.55', '1.60'])
        self.assertEqual(count, 3)

    def test_hydrogen_molecule(self):
        self.assertEqual(qp.bonds([('H', 0., 0., 0.), ('H', .777, 0., 0.)]), {(0, 1)})
        self.assertEqual(qp.bonds([('H', 0., 0., 0.), ('H', 1.6, 0., 0.)]), set())

    def test_axis_has_three_to_seven_ticks_with_exact_labels(self):
        for n in range(-20, 60):
            for low in (0, .1, .35, .5, .9):
                size = 10 ** (n / 20)
                at, digits = qp.ticks(-low * size, (1 - low) * size)
                self.assertTrue(3 <= len(at) <= 7, (size, low, at))
                for x in at:
                    self.assertAlmostEqual(float('%.*f' % (digits, x)), x, places=9)

    def test_white_rims_do_not_cut_into_the_atoms_of_the_bond(self):
        gau(self.at('a.log'), -158., atoms=chain(180))
        gau(self.at('b.log'), -157.99, atoms=chain(60))
        picture = next(f for f in qp.figures(qp.load(self.dir).sets[0]) if f.kind == 'structures').svg
        balls = [tuple(map(float, m)) for m in re.findall(r'<circle cx="([-\d.]+)" cy="([-\d.]+)" r="([\d.]+)"', picture)]
        rims = [tuple(map(float, m)) for m in re.findall(r'<line x1="([-\d.]+)" y1="([-\d.]+)" x2="([-\d.]+)" y2="([-\d.]+)" stroke="#ffffff"', picture)]
        self.assertTrue(balls and rims)
        for x1, y1, x2, y2 in rims:
            for x, y, r in balls:
                off = abs((x2 - x1) * (y1 - y) - (x1 - x) * (y2 - y1)) / math.hypot(x2 - x1, y2 - y1)
                if off < .15:                                    # the atom lies on the line of the bond
                    self.assertGreater(min(math.hypot(x1 - x, y1 - y), math.hypot(x2 - x, y2 - y)), r, (x1, y1, x2, y2, x, y, r))

    def test_wide_letters_need_their_room(self):
        self.assertAlmostEqual(qp.text_width('사이클로헥센', 10), 60)
        self.assertEqual(qp.wrap('사이클로 헥센', 10, 45), ['사이클로', '헥센'])


class Reaction(Folder):
    """R, TS and P with frequencies and better single points, and one file that broke off."""

    def reaction(self):
        for name, E, turn, freqs in (('R', -158., 180, (50., 900., 3000.)), ('TS', -157.97, 120, (-600., 900., 3000.)), ('P', -158.01, 60, (60., 900., 3000.))):
            route = '# opt=(ts,calcfc) freq b3lyp/6-31g(d) empiricaldispersion=gd3bj' if name == 'TS' else '# opt freq b3lyp/6-31g(d) empiricaldispersion=gd3bj'
            gau(self.at(name, 'opt.log'), E, route, chain(turn), ZPE=.13, dH=.14, dG=.1, freqs=freqs)
            gau(self.at(name, 'sp.log'), E - .3, '# m062x/def2tzvp scrf=(smd,solvent=water)', chain(turn), nbf=99, eps=78.3553)
        gau(self.at('R', 'broken.log'), -1., end=False)
        return self.dir

    def lacking(self):
        """A reaction with an intermediate that has no frequencies, and a product that has another level too."""
        for name, E, turn, more in (('R', -158., 180, dict(freqs=(50., 900.))), ('TS1', -157.97, 120, dict(freqs=(-600., 900.))), ('IM', -157.99, 100, {}), ('TS2', -157.98, 90, dict(freqs=(-500., 900.))),
                                    ('P', -158.01, 60, dict(freqs=(60., 900.)))):
            route = '# opt%s%s b3lyp/6-31g(d)' % ('=(ts,calcfc)' * name.startswith('TS'), ' freq' * bool(more))
            gau(self.at(name + '.log'), E, route, chain(turn), **dict(dict(ZPE=.13, dH=.14, dG=.1) if more else {}, **more))
        return self.dir


class Paper(Reaction):
    def paper(self, **k):
        return qp.compose(qp.load(self.reaction(), **k))

    def test_the_level_of_the_structures_is_that_of_those_that_are_shown(self):
        for name, E, turn, method in (('a', -158., 180, 'b3lyp'), ('b', -158.01, 60, 'b3lyp'), ('c', -158.02, 100, 'b3lyp'), ('d', -157.9, 140, 'm062x'), ('e', -157.91, 80, 'm062x')):
            gau(self.at(name + '.log'), E, '# opt freq %s/6-31g(d)' % method, chain(turn), ZPE=.13, dH=.14, dG=.1, freqs=(50., 900.))
        p = qp.load(self.dir, level='M06-2X/6-31G(d)')
        self.assertEqual(([s.label for s in p.sets[0].states], p.sets[0].level), (['e', 'd'], 'M06-2X/6-31G(d)'))
        self.assertEqual([s.G for s in p.sets[0].states], [-157.81, -157.8])
        self.assertNotIn('B3LYP', re.sub('<[^>]+>', '', qp.compose(p).html().partition('Computational methods')[2].partition('Results')[0]))

    def test_a_structure_that_drops_out_last_has_no_part_in_the_level(self):
        """The level is chosen while a is still there. Then b is the only one with a Gibbs energy."""
        gau(self.at('a.log'), -158., '# opt b3lyp/6-31g(d)', chain(180))
        gau(self.at('b.log'), -157.9, '# opt freq m062x/6-31g(d)', chain(60), ZPE=.13, dH=.14, dG=.1, freqs=(50., 900.))
        gau(self.at('b_sp.log'), -158.01, '# b3lyp/6-31g(d)', chain(60))
        gau(self.at('c.log'), -158.02, '# pbe1pbe/6-31g(d)', chain(100))
        g = qp.load(self.dir).sets[0]
        self.assertEqual(([s.label for s in g.states], g.energy, g.level), (['b'], 'G', 'B3LYP/6-31G(d)//M06-2X/6-31G(d)'))

    def test_methods_state_the_levels_and_cite_them(self):
        d = self.paper()
        text = d.text()
        for word in ('Gaussian 16', 'B3LYP-D3(BJ)/6-31G(d)', 'M06-2X/def2-TZVP', 'SMD', 'water', '298.15 K'):
            self.assertIn(word, text)
        refs = [b[1] for b in d.blocks if b[0] == 'refs'][0]
        for who in ('Becke', 'Zhao', 'Weigend', 'Marenich', 'Frisch', 'Hariharan'):
            self.assertTrue(any(who in r for r in refs), who)
        self.assertEqual(sorted(d.cited), list(range(1, len(refs) + 1)))        # nothing cited is missing, nothing listed is uncited

    def test_wide_figures_stand_between_the_columns(self):
        """Not in them: Safari draws what follows such a figure twice."""
        class Boxes(html.parser.HTMLParser):
            def __init__(self):
                super().__init__()
                self.open, self.wide, self.empty = [], [], 0

            def handle_starttag(self, tag, attrs):
                if tag not in ('meta', 'wbr', 'br'):
                    name = dict(attrs).get('class') or ''
                    if 'wide' in name.split():
                        self.wide.append([x for x in self.open if x[1] == 'cols'])
                    self.open.append([tag, name, False])

            def handle_endtag(self, tag):
                self.test.assertEqual(self.open[-1][0], tag)
                self.empty += self.open[-1][1] == 'cols' and not self.open[-1][2]
                self.open.pop()

            def handle_data(self, data):
                for x in self.open if data.strip() else ():
                    x[2] = True

        numbers = {'energy': 'G', 'states': {'R': 0, 'TS': 10, 'P': -5}}
        many = {'energy': 'G', 'states': dict({'R': 0}, **{'%s%d' % (x, k): 5. + k for k in range(1, 9) for x in ('TS', 'IM')})}
        for source, wide in ((self.reaction(), 1), (numbers, 0), (many, 1)):
            page, boxes = qp.compose(qp.load(source)).html(), Boxes()
            boxes.test = self
            boxes.feed(page)
            self.assertNotIn('column-span', page)
            self.assertGreaterEqual(len(boxes.wide), wide)
            self.assertFalse(any(boxes.wide), boxes.wide)
            self.assertEqual((boxes.empty, boxes.open), (0, []))

    def test_one_transition_state_is_named_in_the_singular(self):
        text = qp.compose(qp.load(self.reaction())).text()
        self.assertIn('Minima have no imaginary mode and the transition state has one.', text)
        only = qp.compose(qp.load(self.at('TS'))).text()
        self.assertIn('The transition state has one imaginary mode.', only)
        self.assertNotIn('Minima', only)

    def test_basis_set_references_fit_the_name(self):
        self.assertEqual(qp.basis_refs('6-31G', {'C'}), ['pople'])
        self.assertEqual(qp.basis_refs('6-31+G(d,p)', {'C'}), ['pople', 'polar', 'diffuse'])
        self.assertEqual(qp.basis_refs('6-311G(d,p)', {'Cl'}), ['pople311', 'mclean'])

    def test_results_state_the_numbers(self):
        text = self.paper().text()
        self.assertIn('18.8 kcal/mol', text)          # 0.03 hartree
        self.assertIn('−6.3', text)                   # 0.01 hartree
        self.assertIn('600i', text)

    def test_separate_molecules_are_listed_with_their_own_energies(self):
        folder = self.at('addition')
        for name, E, atoms, route in (('water', -76.4, WATER, 'opt'), ('butane', -158., chain(180), 'opt'), ('TS', -234.3, WATER + turned(chain(180), shift=(0, 0, 4.)), 'opt=(ts,calcfc)'),
                                      ('product', -234.5, WATER + turned(chain(60), shift=(0, 0, 3.)), 'opt')):
            gau(os.path.join(folder, name + '.log'), E, '# %s freq b3lyp/6-31g(d)' % route, atoms, ZPE=.03, dH=.04, dG=.01, freqs=(-500. if name == 'TS' else 100., 900., 1000.))
        p = qp.run(folder, output=self.at('out'), formats=['html', 'xyz', 'csv'])
        table = next(b for b in qp.compose(p).blocks if b[0] == 'tab' and b[1].startswith('S'))
        rows = {qp.plain(r[0]): [qp.plain(x) for x in r] for r in table[4]}
        self.assertEqual(sorted(rows), ['TS', 'butane', 'product', 'water'])
        self.assertTrue(any(x.startswith('−157.990000') for x in rows['butane']), rows['butane'])
        self.assertIn('butane  G = -157.990000 hartree', self.read('out', 'structures.xyz'))
        ways = [x['how'] for x in json.loads(re.search(r'id="sources"[^>]*>(.*?)</script>', self.read('out', 'paper.html'), re.S).group(1))]
        self.assertTrue(any('TS − (butane + water)' in x for x in ways), ways)
        self.assertFalse(any('− butane + water' in x or 'water −' in x for x in ways), ways)
        self.assertIn('zero of the scale', ways)

    def test_what_pathways_share_is_said_once(self):
        d = qp.compose(qp.load({'energy': 'G', 'states': {'R': 0, 'TS1a': 21.3, 'TS1b': 23.9, 'IM': 4.4, 'TS2': 14.1, 'P': -9.2}}))
        text = ' '.join(qp.plain(b[1]) for b in d.blocks if b[0] == 'p')
        self.assertEqual(text.count('The Gibbs energy of P is 9.2 kcal/mol below that of R.'), 1)
        self.assertIn('The highest points along the two pathways are TS1a (21.3) and TS1b (23.9 kcal/mol). The Gibbs', text)
        d = qp.compose(qp.load({'energy': 'G', 'states': {'R': 0, 'endo-TS1': 21.3, 'endo-IM': -8, 'exo-TS1': 23.9, 'exo-IM': 4.4, 'TS2': 14.1, 'P': -9.2}}))
        text = ' '.join(qp.plain(b[1]) for b in d.blocks if b[0] == 'p')
        self.assertIn('(23.9 kcal/mol). Along the endo path the largest climb is 22.1 kcal/mol, from endo-IM to TS2. The Gibbs', text)

    def test_competing_pathways_are_compared(self):
        def text(states):
            d = qp.compose(qp.load({'energy': 'G', 'states': states}))
            return [qp.plain(b[1]).replace('\n', ' ') for b in d.blocks if b[0] in ('p', 'abstract') and 'high' in b[1]]
        self.assertEqual(text({'R': 0, 'TS-RR': 21.0, 'P-RR': -3, 'TS-RS': 22.4, 'P-RS': -4, 'TS-SR': 23.1, 'P-SR': -5, 'TS-SS': 21.9, 'P-SS': -6}), [
            'Nine states were calculated. Of the highest points along the four pathways, TS-RR is the lowest, 21.0 kcal/mol above R.',
            'Figure 1 shows the Gibbs energy profile and Table 1 the relative energies. The highest points along the four pathways are TS-RR (21.0), TS-RS (22.4), TS-SR (23.1), and '
            'TS-SS (21.9 kcal/mol). The Gibbs energies of P-RR, P-RS, P-SR, and P-SS are −3.0, −4.0, −5.0, and −6.0 kcal/mol relative to R.'])
        self.assertEqual(text({'R': 0, 'endo-TS': 20.1, 'exo-TS': 22.3, 'P': -10})[1],
                         'Figure 1 shows the Gibbs energy profile and Table 1 the relative energies. The highest points along the two pathways are endo-TS (20.1) and exo-TS (22.3 kcal/mol). '
                         'The Gibbs energy of P is 10.0 kcal/mol below that of R.')

    def test_pathways_of_one_state_have_no_climb(self):
        d = qp.compose(qp.load({'energy': 'G', 'type': 'reaction', 'states': {'endo-TS': 0, 'TS': 20}}))
        self.assertEqual([qp.plain(b[1]) for b in d.blocks if b[0] == 'p' and 'highest' in b[1]], [
            'Figure 1 shows the Gibbs energy profile and Table 1 the relative energies. The highest point is TS, 20.0 kcal/mol above endo-TS.'])

    def test_every_number_leads_to_its_line(self):
        page = self.paper().html()
        self.assertNotIn('\x01', page)
        sources = json.loads(re.search(r'<script type="application/json" id="sources">(.*?)</script>', page, re.S).group(1))
        used = {int(k) for k in re.findall(r'data-k="(\d+)"', page)}
        self.assertTrue(used and max(used) < len(sources))
        for k in used:
            self.assertTrue(sources[k]['from'], sources[k])
            for name, number, quoted in sources[k]['from']:
                with open(self.at(*name.split('/')), encoding='utf-8') as f:
                    self.assertIn(quoted.replace('&lt;', '<'), f.read().split('\n')[number - 1])

    def test_wording(self):
        text = self.paper().text()
        self.assertIn('Three stationary points were calculated', text)
        self.assertIn('R/sp.log:', text)                 # the printed paper names the file and line too

    def test_only_what_was_optimised_is_a_stationary_point(self):
        """Single points do not say how their structures were made, and typed numbers say even less."""
        abstract = lambda spec: next(qp.plain(b[1]) for b in qp.compose(qp.load(spec)).blocks if b[0] == 'abstract')
        for route, words in (('# %s b3lyp/6-31g(d)', 'Three states were calculated at the B3LYP/6-31G(d) level. The highest, TS, lies 18.8 kcal/mol above R.'),
                             ('# %s freq b3lyp/6-31g(d)', 'Three stationary points were calculated at'), ('# %s opt b3lyp/6-31g(d)', 'Three stationary points were calculated at')):
            with self.subTest(route):
                for name, E, turn in (('R', -158., 180), ('TS', -157.97, 120), ('P', -158.01, 60)):
                    gau(self.at('in', name + '.log'), E, route.replace('%s ', ''), chain(turn))
                self.assertIn(words, abstract(self.at('in')))
        gau(self.at('in', 'TS.log'), -157.97, '# b3lyp/6-31g(d)', chain(120))
        self.assertIn('Three states were calculated', abstract(self.at('in')))                                  # one of them is not
        self.assertIn('Three states were calculated.', abstract({'energy': 'G', 'states': {'R': 0, 'TS': 17.4, 'P': -6.1}}))

    def test_typed_numbers_get_no_made_up_facts(self):
        spec = {'energy': 'G', 'states': {'R': 0, 'TS': 17.4, 'P': -6.1}}
        p = qp.load(spec)
        d = qp.compose(p)
        self.assertNotIn(' K', d.text())
        self.assertNotIn('Supporting Information', d.text())
        self.assertNotIn('temperature', json.loads(qp.as_input(p, '.'))['sets'][0])
        self.assertIn('at 310 K', qp.compose(qp.load(spec, temperature=310)).text())

    def test_conformers(self):
        """Names lose their underscores, and no sentence starts with one."""
        for name, E, turn in (('anti', -158., 180), ('gauche_plus', -157.999, 60), ('gauche_minus', -157.999, -60)):
            gau(self.at(name + '.log'), E, '# opt freq b3lyp/6-31g(d)', chain(turn), ZPE=.13, dH=.14, dG=.1, freqs=(100., 900.))
        d = qp.compose(qp.load({'folder': self.dir, 'reference': 'gauche_plus'}))
        self.assertEqual(sorted(s.label for s in d.p.sets[0].states), ['anti', 'gauche minus', 'gauche plus'])
        for kind, s in (b[:2] for b in d.blocks if b[0] in ('p', 'abstract')):
            self.assertIsNone(re.search(r'(^|\. )[a-z]', qp.plain(s)), s)
        page = d.html()
        self.assertNotIn('gauche_plus<', page)
        self.assertNotIn('-0.000000', page)

    def test_many_conformers(self):
        """The lowest ones in the paper, all of them in the supporting information."""
        for n in range(45):
            gau(self.at('c%02d.log' % n), -158. + n / 1e4, atoms=chain(180 - 2.6 * n))
        d = qp.compose(qp.load(self.dir))
        tables = {b[1]: b for b in d.blocks if b[0] == 'tab'}
        self.assertEqual({k: len(b[4]) for k, b in tables.items()}, {'1': 25, 'S1': 45, 'S2': 45})
        self.assertIn('Supporting Information lists all', d.text())
        self.assertIn('Structures of the 12 lowest conformers', d.text())
        self.assertIn('A total of 45 conformers were calculated', d.text())
        self.assertIsNone(re.search(r'(^|\. |\n)\d+ conformers', d.text()))
        self.assertTrue(any(re.match('The mirror images of .* are not in the set, so they are counted once', c) for c in d.p.sets[0].checks), d.p.sets[0].checks)
        self.assertAlmostEqual(sum(float(qp.plain(r[-1])) for r in tables['S1'][4]), 100, delta=.5)

    def test_a_long_table_may_run_over_pages(self):
        for n in range(45):
            gau(self.at('m%02d.log' % n), -40. * (n + 1), atoms=[(2, 0., 0., 3. * k) for k in range(n + 1)])
        self.assertIn('class="tab wide long"', qp.compose(qp.load(self.dir)).html())

    def test_several_sets(self):
        """One sentence for the level they share, readable names, and nothing said twice."""
        for folder, last, frozen in (('ring_opening', -157.96, 2), ('C3_step', -158.01, 3)):
            for name, E, turn in (('R', -158., 180), ('TS1', -157.97, 120), ('P', last, 60)):
                gau(self.at(folder, name + '.log'), E, '# opt=(modredundant%s) freq b3lyp/6-31g(d)' % (',ts' if name[0] == 'T' else ''), chain(turn),
                    ZPE=.13, dH=.14, dG=.1, freqs=(-600., 100.) if name[0] == 'T' else (50., 100.),
                    extra=' The following ModRedundant input section has been read:\n' + ''.join(' X %7d F\n' % (k + 1) for k in range(frozen)))
        d = qp.compose(qp.load({'folder': self.dir}))
        text = d.text()
        self.assertNotIn('ring_opening', re.sub(r'\S+\.log', '', text))
        abstract = next(b[1] for b in d.blocks if b[0] == 'abstract')
        self.assertEqual(abstract.count('6-31G(d)'), 1)
        self.assertIn('Two or three atoms were held fixed.', text)
        self.assertEqual(qp.plain(next(b[1] for b in d.blocks if b[0] == 'p' and 'ighest' in b[1] and '25.1' in b[1])).count('25.1'), 1)

    def test_left_out_files_are_listed(self):
        text = self.paper().text()
        self.assertIn('R/broken.log', text)
        self.assertIn('stops before the end', text)

    def test_own_words_are_used(self):
        text = self.paper(title='My title', authors='A. Kim, B. Lee', abstract='My abstract.', introduction='First.\n\nSecond.').text()
        for word in ('My title', 'A. Kim, B. Lee', 'My abstract.', 'Introduction', 'Second.'):
            self.assertIn(word, text)

    def test_asterisks_of_basis_sets_are_no_emphasis(self):
        words = 'We used 6-31G* for C, 6-31G* for H and 6-31G** later. The n → π* and π → π* states of %s-butene are %s π*.'
        d = self.paper(title='The 6-31G* and 6-311G** basis sets', introduction=words % ('*cis*', '**not**'))
        self.assertIn(words % ('cis', 'not'), d.text())
        page = d.html()
        self.assertIn(words % ('<i>cis</i>', '<b>not</b>'), page)
        self.assertIn('<title>The 6-31G* and 6-311G** basis sets', page)
        self.assertIn('Δ<i>G</i>', page)
        with zipfile.ZipFile(io.BytesIO(qp.docx(d))) as z:
            text = re.sub(r'<[^>]*>', '', z.read('word/document.xml').decode())
        for part in ('The 6-31G* and 6-311G** basis sets', words % ('cis', 'not')):
            self.assertIn(part, text)

    def test_text_from_the_input_is_not_run_as_html(self):
        page = self.paper(title='<script>alert(1)</script>', introduction='a < b & c').html()
        self.assertNotIn('<script>alert', page)
        self.assertIn('a &lt; b &amp; c', page)


class Lines(unittest.TestCase):
    """Where a line of the text may end."""

    def test_a_number_stays_with_its_unit_and_its_name(self):
        for text, want in (('The barrier is 18.8 kcal/mol at 298.15 K.', 'The barrier is 18.8~<nobr>kcal/mol</nobr> at 298.15~K.'),
                           ('Minimum B, at CV1 = 1.5 Å and ψ = −85°, lies', 'Minimum B, at CV1~=~1.5~Å and ψ~=~−85°, lies'),
                           ('Figure 1 and Table S2 show 12 states', 'Figure~1 and Table~S2 show 12 states'),
                           ('2.3 ± 0.4 mg/mL (50 °C)', '2.3~±~0.4~<nobr>mg/mL</nobr> (50~°C)'),
                           ('Values are in kcal/mol.', 'Values are in <nobr>kcal/mol.</nobr>'),
                           ('at d(C–H) = 1.65 Å', 'at <nobr>d(C–H)</nobr>~=~1.65~Å'),
                           ('B3LYP/6-31G(d) and R/ts.log', '<nobr>B3LYP</nobr>/<wbr><nobr>6-31G(d)</nobr> and <nobr>R</nobr>/<wbr><nobr>ts.log</nobr>')):
            self.assertEqual(qp.prose(text).replace('\xa0', '~'), want)
        self.assertEqual(qp.prose('The mode is \x013\x03509i\x02 cm⁻¹, not 12i cm⁻¹.').replace('\xa0', '~'), 'The mode is <a data-k="3">509i</a>~cm<sup>−1</sup>, not 12i~cm<sup>−1</sup>.')
        self.assertEqual(qp.prose('\x013\x0318.8 kcal/mol\x02 above \x014\x032.5\x02 Å').replace('\xa0', '~'), '<a data-k="3">18.8~<nobr>kcal/mol</nobr></a> above <a data-k="4">2.5</a>~Å')


PLAIN = ['docx', 'html', 'json', 'csv', 'xyz', 'svg']                # what can be written without a browser


class Output(Reaction):
    def run_(self, source=None, **k):
        k.setdefault('formats', PLAIN)
        return qp.run(source or self.reaction(), output=self.at('out'), **k)

    def test_what_an_output_does_not_say(self):
        with self.subTest('no charge'):
            gau(self.at('a', 'one.log'), -76.4)
            path = gau(self.at('a', 'two.log'), -1.17, atoms=[(1, 0, 0, 0), (1, 0, 0, .74)], nbf=4)
            with open(path, encoding='utf-8') as f:
                text = f.read()
            with open(path, 'w', encoding='utf-8') as f:
                f.write(text.replace(' Charge =  0 Multiplicity = 1\n', ''))
            self.assertEqual(len(qp.run(self.at('a'), output=self.at('out_a'), formats=PLAIN).sets[0].states), 2)
        with self.subTest('no infrared band'):
            gau(self.at('b', 'one.log'), -76.4, '# freq b3lyp/6-31g(d)', freqs=(-500.,))
            p = qp.run(self.at('b'), output=self.at('out_b'), formats=PLAIN)
            self.assertNotIn('Figure_3.svg', os.listdir(self.at('out_b', 'figures')))
        with self.subTest('two atoms at one place'):
            gau(self.at('c', 'one.log'), -76.4, atoms=WATER + WATER[:1])
            qp.run(self.at('c'), output=self.at('out_c'), formats=PLAIN)
        with self.subTest('no coordinates'):
            for name in ('opt', 'freq'):
                os.makedirs(self.at('d', 'R'), exist_ok=True)
                shutil.copy(os.path.join(DATA, 'xtb_freq.out.gz'), self.at('d', 'R', name + '.out.gz'))
            p = qp.run(self.at('d'), output=self.at('out_d'), formats=PLAIN)
            self.assertEqual([s.label for s in p.sets[0].states], ['R'])
            self.assertNotIn('another geometry', ' '.join(p.sets[0].checks))

    def test_one_call_writes_everything(self):
        p = self.run_()
        self.assertEqual(sorted(os.listdir(self.at('out'))), ['figures', 'numbers.csv', 'paper.docx', 'paper.html', 'paper.json', 'structures.xyz'])
        self.assertEqual(sorted(os.listdir(self.at('out', 'figures'))), ['Figure_1.svg', 'Figure_2.svg'])
        self.assertEqual(p.outputs['docx'], self.at('out', 'paper.docx'))
        self.assertNotIn('data-k', self.read('out', 'figures', 'Figure_1.svg'))

    def test_default_folder_is_named_after_the_input(self):
        here = os.getcwd()
        self.addCleanup(os.chdir, here)
        gau(self.at('butane', 'a.log'), -158., atoms=chain(180))
        gau(self.at('butane', 'b.log'), -157.99, atoms=chain(60))
        os.chdir(self.dir)
        qp.run('butane', formats=['csv'])
        self.assertEqual(sorted(os.listdir(self.at('butane_paper'))), ['numbers.csv', 'paper.json'])      # the input is always kept

    def test_files_of_others_are_not_overwritten(self):
        os.makedirs(self.at('out'))
        with open(self.at('out', 'paper.docx'), 'w', encoding='utf-8') as f:
            f.write('mine')
        with self.assertRaises(qp.InputError):
            self.run_()
        self.assertEqual(self.read('out', 'paper.docx'), 'mine')

    def edit(self, old, new, *names):
        text = self.read('out', *names)
        self.assertIn(old, text)
        with open(self.at('out', *names), 'w', encoding='utf-8') as f:
            f.write(text.replace(old, new, 1))

    def test_what_was_edited_by_hand_is_kept(self):
        self.run_()
        self.edit('<svg', '<!-- mine --><svg', 'figures', 'Figure_1.svg')
        self.edit('kcal/mol', 'kcal/mol (mine)', 'numbers.csv')
        self.edit('<main>', '<main>mine', 'paper.html')
        with zipfile.ZipFile(self.at('out', 'paper.docx'), 'a') as z:
            z.writestr('mine', '')
        files = ['Figure_1.svg', 'numbers.csv', 'paper.docx', 'paper.html']
        want = ['figures', 'numbers-2.csv', 'numbers.csv', 'paper-2.docx', 'paper-2.html', 'paper.docx', 'paper.html', 'paper.json', 'structures.xyz']
        for _ in range(2):                                      # the second time the new ones are written again, not a third set
            p = qp.run(self.dir, output=self.at('out'), formats=PLAIN)
            self.assertEqual(sorted(os.listdir(self.at('out'))), want)
            self.assertEqual(sorted(os.listdir(self.at('out', 'figures'))), ['Figure_1-2.svg', 'Figure_1.svg', 'Figure_2.svg'])
            self.assertEqual(sorted(p.notes), ['%s was edited after it was written, so it was kept. The new one is %s.' % (x, re.sub(r'(\.\w+)$', r'-2\1', x)) for x in files])
        for names in (('figures', 'Figure_1.svg'), ('numbers.csv',), ('paper.html',)):
            self.assertIn('mine', self.read('out', *names))
        self.assertEqual({os.path.basename(x) for x in p.made} & {'Figure_1.svg', 'numbers.csv', 'numbers-2.csv', 'Figure_1-2.svg'}, {'numbers-2.csv', 'Figure_1-2.svg'})
        self.assertEqual(os.path.basename(p.outputs['csv']), 'numbers-2.csv')

    def test_files_of_an_earlier_run_are_known(self):
        self.run_()
        for formats in (['docx'], PLAIN):
            p = qp.run(self.dir, output=self.at('out'), formats=formats)
            self.assertEqual(p.notes, [])
        self.assertEqual(sorted(os.listdir(self.at('out'))), ['figures', 'numbers.csv', 'paper.docx', 'paper.html', 'paper.json', 'structures.xyz'])

    def test_a_figure_that_is_not_needed_any_more(self):
        self.run_()
        self.edit('<svg', '<!-- mine --><svg', 'figures', 'Figure_1.svg')
        qp.run({'states': [{'label': 'A', 'G': 0}, {'label': 'B', 'G': 2.5}]}, output=self.at('out'), formats=PLAIN)
        self.assertEqual(sorted(os.listdir(self.at('out', 'figures'))), ['Figure_1-2.svg', 'Figure_1.svg'])

    def test_notes_and_formats_in_the_input_are_kept(self):
        self.run_()
        path = self.at('out', 'paper.json')
        spec = json.loads(self.read('out', 'paper.json'))
        spec['// note'], spec['formats'] = 'checked with Mia', ['csv']
        spec['sets'][0]['// why'], spec['sets'][0]['states'][1]['// see'] = ['page 3', 'page 4'], {'book': 7}
        with open(path, 'w', encoding='utf-8') as f:
            json.dump(spec, f)
        for _ in range(2):
            p = qp.run(path)
            self.assertEqual((sorted(p.outputs), p.notes), (['csv', 'json'], []))
        new = json.loads(self.read('out', 'paper.json'))
        self.assertEqual((new['// note'], new['formats']), ('checked with Mia', ['csv']))
        self.assertEqual((new['sets'][0]['// why'], new['sets'][0]['states'][1]['// see']), (['page 3', 'page 4'], {'book': 7}))
        self.assertEqual(new['sets'], spec['sets'])

    def test_a_file_that_is_open_elsewhere_gets_a_neighbour(self):
        self.run_()
        real = open

        def locked(path, mode='r', *a, **k):
            if 'w' in mode and str(path).endswith(('paper.docx', 'numbers.csv')):
                raise PermissionError(13, 'Permission denied', path)
            return real(path, mode, *a, **k)

        with unittest.mock.patch.object(qp, 'open', locked, create=True):
            p = qp.run(self.dir, output=self.at('out'), formats=PLAIN)
        self.assertEqual([os.path.basename(p.outputs[k]) for k in ('docx', 'csv', 'html')], ['paper-2.docx', 'numbers-2.csv', 'paper.html'])
        self.assertTrue(any('paper-2.docx' in x for x in p.notes), p.notes)

    def test_table_of_numbers_names_file_and_line(self):
        self.run_()
        with open(self.at('out', 'numbers.csv'), encoding='utf-8-sig', newline='') as f:
            rows = list(csv.DictReader(f))
        top = next(r for r in rows if r['state'] == 'TS' and r['quantity'] == 'ΔG')
        self.assertAlmostEqual(float(top['value']), .03 * 627.5094740631, places=4)
        self.assertEqual(top['unit'], 'kcal/mol')
        read = [r for r in rows if r['file']]
        self.assertGreater(len(read), 9)
        for r in read:
            with open(self.at(*r['file'].split('/')), encoding='utf-8') as f:
                self.assertEqual(f.read().split('\n')[int(r['line']) - 1].strip()[:160], r['text'].strip())

    def test_written_input_gives_the_same_paper(self):
        a = self.run_(title='My title', unit='kJ/mol')
        path = self.at('out', 'paper.json')
        b = qp.load(path)
        self.assertEqual([(s.label, float(s.dE)) for s in b.sets[0].states], [(s.label, float(s.dE)) for s in a.sets[0].states])
        self.assertEqual((b.spec['title'], b.sets[0].unit, b.sets[0].energy, b.sets[0].reference), ('My title', 'kJ/mol', 'G', 'R'))
        self.assertEqual([(os.path.basename(x.file), x.why) for x in b.left], [(os.path.basename(x.file), x.why) for x in a.left])

    def test_states_can_be_renamed_and_reordered_in_the_written_input(self):
        self.run_()
        path = self.at('out', 'paper.json')
        with open(path, encoding='utf-8') as f:
            spec = json.load(f)
        states = spec['sets'][0]['states']
        states[0]['label'] = spec['sets'][0]['reference'] = 'Reactant'
        states[1], states[2] = states[2], states[1]
        with open(path, 'w', encoding='utf-8') as f:
            json.dump(spec, f)
        p = qp.run(path, formats=PLAIN)                             # goes back to the folder it came from
        self.assertEqual([s.label for s in p.sets[0].states], ['Reactant', 'P', 'TS'])
        self.assertEqual(os.path.dirname(p.outputs['html']), self.at('out'))

    def test_typed_numbers_and_sums_survive_the_round_trip(self):
        spec = {'states': [{'label': 'A', 'E': -76.4001}, {'label': 'B', 'E': -158.0002}, {'label': 'A + B', 'sum': ['A', 'B']}, {'label': 'AB', 'E': -234.4103}]}
        a = self.run_(spec)
        b = qp.load(self.at('out', 'paper.json'))
        self.assertEqual([(s.label, float(s.value)) for s in a.sets[0].states], [(s.label, float(s.value)) for s in b.sets[0].states])

    def test_zero_follows_the_states_unless_it_was_chosen(self):
        self.run_()
        path = self.at('out', 'paper.json')
        with open(path, encoding='utf-8') as f:
            spec = json.load(f)
        spec['sets'][0]['states'].reverse()
        self.assertEqual(qp.load(dict(spec, folder=self.dir)).sets[0].reference, 'P')
        spec['sets'][0]['reference'] = 'R'
        self.assertEqual(qp.load(dict(spec, folder=self.dir)).sets[0].reference, 'R')

    def test_the_reported_energy_has_its_name_in_the_text(self):
        for energy, name in (('G', 'Gibbs energy'), ('H', 'enthalpy'), ('E0', 'energy'), ('E', 'electronic energy')):
            p = qp.load({'energy': energy, 'states': {'R': 0, 'TS': 20, 'P': -4}})
            text = text_of(qp.compose(p).html())
            self.assertEqual(text.count('The %s of P is 4.0 kcal/mol below that of R.' % name), 2, energy)      # abstract and results

    def test_references_of_a_basis_set_with_an_unknown_element(self):
        self.assertEqual(qp.basis_refs('6-31G(d)', ['', 'C']), qp.basis_refs('6-31G(d)', ['C']))

    def test_formula_in_the_title(self):
        self.run_()
        self.assertIn('C₄H₂', json.loads(self.read('out', 'paper.json'))['title'])
        page = qp.compose(qp.load(self.at('out', 'paper.json'))).html()
        self.assertIn('C<sub>4</sub>H<sub>2</sub>', page)

    def test_two_states_of_one_name(self):
        with self.assertRaises(qp.InputError):
            qp.load({'states': [{'label': 'a', 'E': -1.}, {'label': 'a', 'E': -2.}]})

    def test_structures(self):
        self.run_()
        with open(self.at('out', 'structures.xyz'), encoding='utf-8') as f:
            lines = f.read().split('\n')
        n = len(chain(180))
        self.assertEqual([lines[k * (n + 2)] for k in range(3)], [str(n)] * 3)
        self.assertIn('TS', lines[n + 3])
        self.assertEqual(len(lines), 3 * (n + 2) + 1)

    def test_word_file_is_sound(self):
        self.run_(title='A & B')
        with zipfile.ZipFile(self.at('out', 'paper.docx')) as z:
            self.assertIsNone(z.testzip())
            parts = {n: z.read(n) for n in z.namelist()}
        for n, b in parts.items():
            if n.endswith(('.xml', '.rels')):
                ET.fromstring(b)
        body = parts['word/document.xml'].decode()
        words = re.sub(r'<[^>]+>', '', body)
        for x in ('A &amp; B', 'Computational methods', 'M06-2X/def2-TZVP', '18.8', 'Supporting Information', 'R/sp.log:'):
            self.assertIn(x, words)
        self.assertNotIn('\x01', body)
        self.assertNotIn('^{', words)
        rels = re.findall(r'Id="(\w+)"[^>]*Target="([^"]+)"', parts['word/_rels/document.xml.rels'].decode())
        self.assertEqual(len(rels), len(dict(rels)))
        self.assertLessEqual(set(re.findall(r'r:(?:embed|id)="(\w+)"', body)), set(dict(rels)))
        for _, target in rels:
            self.assertTrue(target.startswith('http') or 'word/' + target in parts, target)
        self.assertEqual(sum(n.endswith('.svg') for n in parts), 2)

    def test_numbers_in_word_tables_are_whole(self):
        """The names of the files stand under them. Long names get what is left, and no number breaks."""
        for name, E, turn, freq in (('R', -158., 180, 50.), ('TS', -157.97, 120, -600.), ('P', -158.01, 60, 60.)):
            gau(self.at('in', name + '_from_the_second_scan_b3lyp_631gd_opt_freq.log'), E, '# opt%s freq b3lyp/6-31g(d)' % ('=(ts,calcfc)' * (name == 'TS')), chain(turn), ZPE=.13, dH=.14, dG=.1, freqs=(freq, 900.))
        qp.run(self.at('in'), output=self.at('out'), formats=['docx'])
        with zipfile.ZipFile(self.at('out', 'paper.docx')) as z:
            tables = re.findall('<w:tbl>.*?</w:tbl>', z.read('word/document.xml').decode())
        self.assertEqual(len(tables), 2)
        for t in tables:
            widths = [int(x) / 20 for x in re.findall('<w:gridCol w:w="([0-9]+)"', t)]
            self.assertLessEqual(sum(widths), qp.TEXT_WIDTH)
            for row in re.findall('<w:tr>.*?</w:tr>', t):
                for width, cell in zip(widths, re.findall('<w:tc>.*?</w:tc>', row)):
                    for word in ''.join(re.findall('<w:t [^>]*>([^<]*)', cell.partition('<w:br/>')[0])).split():
                        self.assertLessEqual((1.1 if '<w:b/>' in cell else 1.02) * qp.text_width(word, 8) + 6, width, (word, widths))

    def test_a_reference_stays_on_one_page_in_word(self):
        self.run_()
        with zipfile.ZipFile(self.at('out', 'paper.docx')) as z:
            styles = dict(re.findall(r'<w:style [^>]*w:styleId="(\w+)".*?<w:pPr>(.*?)</w:pPr>', z.read('word/styles.xml').decode()))
        self.assertTrue(styles['Reference'].startswith('<w:keepLines/>'), styles['Reference'])
        self.assertTrue(styles['Normal'].startswith('<w:widowControl/>'), styles['Normal'])     # and of a paragraph two lines at least

    @unittest.skipUnless(qp.browser(), 'needs Chrome, Chromium or Edge')
    def test_pdf_and_png(self):
        self.run_(formats=['pdf', 'png'])
        with open(self.at('out', 'paper.pdf'), 'rb') as f:
            self.assertEqual(f.read(5), b'%PDF-')
        with open(self.at('out', 'figures', 'Figure_1.png'), 'rb') as f:
            self.assertEqual(f.read(8), b'\x89PNG\r\n\x1a\n')

    def test_a_temporary_folder_that_cannot_be_deleted(self):
        left = []
        self.addCleanup(lambda: [shutil.rmtree(x, True) for x in left])
        def run(command, **_):
            left.extend(os.path.dirname(x[16:]) for x in command if x.startswith('--user-data-dir='))
            return subprocess.CompletedProcess(command, 0, b'drawn', b'')
        with unittest.mock.patch.object(qp, 'browser', lambda: '/opt/x/chrome'), unittest.mock.patch.object(qp.subprocess, 'run', run), \
                unittest.mock.patch.object(os, 'rmdir', side_effect=OSError(39, 'Directory not empty')):
            self.assertEqual(qp.browse('<p>'), b'drawn')
        self.assertTrue(left)

    def test_a_browser_without_its_libraries(self):
        said = b'/opt/x/chrome: error while loading shared libraries: libatk-1.0.so.0: cannot open shared object file: No such file or directory\n'
        with unittest.mock.patch.object(qp, 'browser', lambda: '/opt/x/chrome'), \
                unittest.mock.patch.object(qp.subprocess, 'run', lambda *a, **k: subprocess.CompletedProcess(a, 127, b'', said)):
            p = self.run_(formats=['pdf'])
        self.assertEqual(p.notes, ['No PDF: chrome does not start on this computer, libatk-1.0.so.0 is missing. Open paper.html in a browser and print it to a PDF.'])

    def test_unknown_format(self):
        with self.assertRaises(qp.InputError) as e:
            self.run_(formats=['doc'])
        self.assertIn('docx', str(e.exception))


class WithTables(Folder):
    def put(self, name, text, encoding='utf-8'):
        os.makedirs(os.path.dirname(self.at(name)), exist_ok=True)
        with open(self.at(name), 'wb') as f:
            f.write(text if isinstance(text, bytes) else text.encode(encoding))
        return self.at(name)


class Tables(WithTables):
    """CSV files and other columns of numbers."""
    REPORT = '''# Umbrella sampling of an example, made-up numbers
# s1 result: R +0.00 (xi -1.00), TS +9.10 (xi +0.00)
# s1 window | target | <xi> | C-H
w01 | -1.0 | -0.97 | 1.11
w02 | 0.0 | 0.05 | 1.31
w03 | 1.0 | 0.98 | 2.61
#
# s1 PMF: xi | F kcal/mol (first state = 0, smoothed) | half1 | half2
-1.0 0.00 0.1 -0.1
-0.5 4.10 4.2 4.0
+0.0 9.10 9.3 +nan
+0.5 5.30 5.1 5.5
+1.0 2.00 2.2 1.8
#
# s2 window | target | <xi> | C-H
w01 | -0.5 | -0.52 | 1.12
w02 | 0.5 | 0.49 | 2.25
#
# s2 PMF: xi | F kcal/mol (first state = 0, smoothed) | half1 | half2
-0.5 0.00 0.2 -0.2
+0.0 6.40 6.3 6.5
+0.5 3.20 3.0 3.4
+1.0 -4.00 -4.1 -3.9
'''

    def columns(self, text, name='a.csv', encoding='utf-8'):
        """[(name, unit, values)] of the columns; the cells for one that holds words."""
        t = qp.read_table(self.put(name, text, encoding))
        return [(c.name, c.unit, c.cells if c.values is None else c.values) for c in t.columns]

    def test_columns_with_their_names_and_units(self):
        want = [('CV', 'Å', [1., 1.5, 2.]), ('PMF', 'kcal/mol', [0., 12.3, -4.])]
        for text in ('CV (Å),PMF (kcal/mol)\n1.0,0.0\n1.5,12.3\n2.0,-4\n', 'CV [Å], PMF [kcal/mol]\r\n1.0, 0.0\r\n1.5, 12.3\r\n2.0, −4\r\n',
                     'CV / Å\tPMF / kcal mol-1\n1.0\t0.0\n1.5\t12.3\n2.0\t-4.0\n', 'CV (Å);PMF (kcal/mol)\n1,0;0,0\n1,5;12,3\n2,0;-4,0\n',
                     'sep=;\r\nCV (Å);PMF (kcal/mol)\r\n1,0;0,0\r\n1,5;12,3\r\n2,0;-4,0\r\n', 'CV,PMF\nÅ,kcal/mol\n1.0,0.0\n1.5,12.3\n2.0,-4.0\n',
                     'CV,PMF\n(Å),(kcal/mol)\n1.0,0.0\n1.5,12.3\n2.0,-4.0\n', '# CV (Å)  PMF (kcal/mol)\n  1.0   0.0\n  1.5  12.3\n  2.0  -4.0\n',
                     '#CV (Å),PMF (kcal/mol)\n1.0,0.0\n1.5,12.3\n2.0,-4.0\n', '"CV (Å)","PMF (kcal/mol)"\n"1.0","0.0"\n"1.5","12.3"\n"2.0","-4.0"\n',
                     'CV (Å),PMF (kcal/mol),,\n1.0,0.0,,\n1.5,12.3,,\n2.0,-4.0,,\n,,,\n', ',CV (Å),PMF (kcal/mol)\n0,1.0,0.0\n1,1.5,12.3\n2,2.0,-4.0\n',
                     'CV (Å),PMF (kcal/mol)\n1.0D+00,0.0E0\n1.5,1.23e1\n2.0,-4.0\n'):
            with self.subTest(text):
                self.assertEqual(self.columns(text), want)

    def test_what_spreadsheets_save(self):
        """Encodings, titles above the table, empty and unreadable cells, numbers with their errors."""
        self.assertEqual(self.columns('CV (Å),PMF\n1.0,0.0\n2.0,3.5\n', encoding='utf-8-sig')[0], ('CV', 'Å', [1., 2.]))
        self.assertEqual(self.columns('CV (Å)\tPMF\n1.0\t0.0\n2.0\t3.5\n', encoding='utf-16')[0], ('CV', 'Å', [1., 2.]))
        with unittest.mock.patch('locale.getpreferredencoding', return_value='UTF-8'):
            self.assertEqual(self.columns('상태,자유 에너지\n반응물,0.0\n생성물,3.5\n', encoding='cp949'), [('상태', '', ['반응물', '생성물']), ('자유 에너지', '', [0., 3.5])])
            self.assertEqual(self.columns('CV (Å),RMSF (Å²)\n1.0,0.0\n2.0,3.5\n', encoding='cp1252')[1], ('RMSF', 'Å²', [0., 3.5]))
        t = qp.read_table(self.put('t.csv', 'Energies of the path\n\nState,G (kJ/mol),Note\nR,0,\nTS,72.5,"by hand, twice"\nP,n/a,\n'))
        self.assertEqual((t.title, [c.name for c in t.columns], t.columns[1].values, t.at, t.texts[1]), ('Energies of the path', ['State', 'G', 'Note'], [0., 72.5, None], [4, 5, 6], 'TS,72.5,"by hand, twice"'))
        for cells, values, errors in ((('12.3 ± 0.4', '8 ± 1'), [12.3, 8.], [.4, 1.]), (('12.3 +/- 0.4', '8+-1'), [12.3, 8.], [.4, 1.]), (('12.3(4)', '8.05(12)'), [12.3, 8.05], [.4, .12]),
                                      (('12.3 (0.4)', '8.0'), [12.3, 8.], [.4, None])):
            c = qp.read_table(self.put('e.csv', 'Variant,k\nWT,%s\nK45A,%s\n' % cells)).columns[1]
            self.assertEqual((c.values, [e and round(e, 9) for e in c.errors]), (values, errors))
        for text, want in (('a,45 %\nb,12%', ('x', '%', [45., 12.])), ('a,88.3 kJ/mol\nb,12 kJ/mol', ('x', 'kJ/mol', [88.3, 12.])), ('a,1.2×10⁻⁵\nb,3 x 10^-4', ('x', '', [1.2e-5, 3e-4])),
                           ('a,"12,345.5"\nb,"1,234"', ('x', '', [12345.5, 1234.])), ('a;12.345,5\nb;1,25', ('x', '', [12345.5, 1.25])), ('a,<0.1\nb,2.5\nc,3.1', ('x', '', [None, 2.5, 3.1])),
                           ('a,1e999\nb,2\nc,1_000\nd,3', ('x', '', [None, 2., None, 3.])), ('a,4.2,\nb,,\nc,-,\nd,5,', ('x', '', [4.2, None, None, 5.]))):
            with self.subTest(text):
                self.assertEqual(self.columns(('n;x\n' if ';' in text else 'n,x\n') + text + '\n')[1], want)

    def test_columns_of_other_programs(self):
        """GROMACS, PLUMED and WHAM say in comments what the columns are."""
        xvg = """# This file was created by gmx rms
@    title "RMSD of the protein"
@    xaxis  label "Time (ns)"
@    yaxis  label "RMSD (nm)"
@TYPE xy
@ s0 legend "Chain A"
@ s1 legend "Chain B"
   0.0   0.0005  0.0004
   0.1   0.1101  0.0921
"""
        self.assertEqual(self.columns(xvg, 'rmsd.xvg'), [('Time', 'ns', [0., .1]), ('Chain A', 'nm', [.0005, .1101]), ('Chain B', 'nm', [.0004, .0921])])
        self.assertEqual(qp.read_table(self.at('rmsd.xvg')).title, 'RMSD of the protein')
        one = xvg.replace('@ s0 legend "Chain A"\n@ s1 legend "Chain B"\n', '').replace('  0.0004', '').replace('  0.0921', '').replace('RMSD (nm)', '\\xD\\f{}G (kJ mol\\S-1\\N)')
        self.assertEqual(self.columns(one, 'one.xvg')[1], ('ΔG', 'kJ/mol', [.0005, .1101]))
        self.assertEqual(self.columns('#! FIELDS d1 file.free der_d1\n#! SET min_d1 0.1\n 0.10 12.5 -3.0\n 0.12 11.0 -2.0\n', 'fes.dat'),
                         [('d1', '', [.1, .12]), ('Free energy', '', [12.5, 11.]), ('der d1', '', [-3., -2.])])
        self.assertEqual([c[:2] for c in self.columns('residue PMF_(kcal/mol)\n1 2.5\n2 3.5\n', 'a.dat')], [('residue', ''), ('PMF', 'kcal/mol')])
        self.assertEqual(self.columns('#Coor\t\tFree\t\t+/-\t\tProb\t\t+/-\n1.05\t0.500\t0.02\t0.10\t0.01\n1.15\t0.000\t0.03\t0.90\t0.02\n#Window\t\tFree\t\t+/-\n#0\t0.0\t0.0\n', 'pmf.dat'),
                         [('Coordinate', '', [1.05, 1.15]), ('Free energy', '', [.5, 0.]), ('+/-', '', [.02, .03]), ('Probability', '', [.1, .9]), ('+/-', '', [.01, .02])])
        self.assertEqual(self.columns('1.0 0.0\n1.5 12.3\n', 'bare.dat'), [('Column 1', '', [1., 1.5]), ('Column 2', '', [0., 12.3])])

    def test_headings_that_are_numbers(self):
        """Runs 1 to 3, or temperatures. The first row is a heading if its first cell does not go with those below."""
        for text, want in (('Time (ns),1,2,3\n0.0,0.1,0.2,0.1\n0.1,0.2,0.2,0.3\n0.2,0.3,0.1,0.2\n', ['Time (ns)', '1', '2', '3']), ('Variant,298,310\nWT,1.0,2.0\nK45A,3.0,4.0\n', ['Variant', '298', '310']),
                           (',298,310\nWT,1.0,2.0\nK45A,3.0,4.0\n', ['', '298', '310']), ('Runs of the mutant\nt 1 2\n0 1.0 2.0\n1 2.0 3.0\n', ['t', '1', '2']), ('WT,1.0,2.0\nK45A,3.0,4.0\n', ['', '', '']),
                           ('CV,PMF\nstart,0\n1,2\n2,3\n', ['CV', 'PMF']), ('# a b c\nstart 0 1\n1 2 3\n2 3 4\n', ['a', 'b', 'c']), ('start,0,0\n1,2,3\n2,3,4\n', ['', '', ''])):
            with self.subTest(text):
                t = qp.read_table(self.put('a.csv', text))
                self.assertEqual(([c.head for c in t.columns], len(t.at)), (want, text.count('\n') - (want[-1] != '' and text[:2] != '# ') - ('Runs' in text) - (text[:2] == '# ')))

    def test_words_above_columns_with_blanks(self):
        """A line above the names, or one whose words do not fit the columns, is a title."""
        for text, want in (('RMSD of the protein\ntime rmsd\n0 1.0\n1 2.0\n', ('RMSD of the protein', ['time', 'rmsd'])), ('Runs of the mutant\n5 1.0 2.0\n6 2.0 3.0\n', ('Runs of the mutant', ['', '', ''])),
                           ('residue PMF (kcal/mol)\n1 1.0\n2 2.0\n', ('', ['residue', 'PMF (kcal/mol)'])), ('Free energy\nCV (A) PMF (kcal/mol)\n1 1.0\n2 2.0\n', ('Free energy', ['CV (A)', 'PMF (kcal/mol)'])),
                           ('time d\n(ns) (nm)\n0 1.0\n1 2.0\n', ('', ['time', 'd']))):
            t = qp.read_table(self.put('a.dat', text))
            self.assertEqual((t.title, [c.head for c in t.columns]), want, text)

    def test_what_gromacs_draws(self):
        """The label of the axis is the quantity of all curves. Units in a row belong to them in their order, or by their names."""
        def plot(title, label, *legends):
            head = '@    title "%s"\n@    xaxis  label "Time (ps)"\n@    yaxis  label "%s"\n@TYPE xy\n' % (title, label) + ''.join('@ s%d legend "%s"\n' % x for x in enumerate(legends))
            t = qp.load(self.put('a.xvg', head + ''.join('%d %s\n' % (k, ' '.join('%.1f' % (k % 3 + i) for i in range(max(1, len(legends))))) for k in range(9)))).tables[0]
            return t.name, [y.title for y in t.ys], t.axis
        for given, want in ((('RMSD', 'RMSD (nm)', 'Backbone'), ('RMSD', ['RMSD (nm)'], '')),
                            (('RMSD', 'RMSD (nm)', 'Chain A', 'Chain B'), ('RMSD', ['Chain A (nm)', 'Chain B (nm)'], 'RMSD')),
                            (('RMS fluctuation', '(nm)'), ('RMS fluctuation', ['RMS fluctuation (nm)'], '')),
                            (('GROMACS Energies', '(kJ/mol)', 'Potential'), ('GROMACS Energies', ['Potential (kJ/mol)'], '')),
                            (('GROMACS Energies', '(kJ/mol)', 'Potential', 'Kinetic En.'), ('GROMACS Energies', ['Potential (kJ/mol)', 'Kinetic En. (kJ/mol)'], '')),
                            (('GROMACS Energies', '(K), (bar)', 'Temperature', 'Pressure'), ('GROMACS Energies', ['Temperature (K)', 'Pressure (bar)'], '')),
                            (('GROMACS Energies', '(kJ/mol), (K), (bar), (kg/m^3), (nm), (nm^3)', 'LJ-14', 'Total Energy', 'Temperature', 'Pres-XX', 'Density', 'Box-X', 'Volume', 'T-System'),
                             ('GROMACS Energies', ['LJ-14 (kJ/mol)', 'Total Energy (kJ/mol)', 'Temperature (K)', 'Pres-XX (bar)', 'Density (kg/m³)', 'Box-X (nm)', 'Volume (nm³)', 'T-System (K)'], '')),
                            (('Umbrella potential', 'E (kJ mol\\S-1\\N)'), ('Umbrella potential', ['E (kJ/mol)'], '')),
                            (('Hydrogen Bonds', 'Number', 'Hydrogen bonds', 'Pairs within 0.35 nm'), ('Hydrogen Bonds', ['Hydrogen bonds', 'Pairs within 0.35 nm'], 'Number'))):
            with self.subTest(given):
                self.assertEqual(plot(*given), want)
        text = qp.compose(qp.load(self.put('two.xvg', '@ title "RMSD"\n@ xaxis  label "Time (ps)"\n@ yaxis  label "RMSD (nm)"\n@ s0 legend "A"\n@ s1 legend "B"\n' + ''.join('%d 0.%d 0.%d\n' % (k, k % 3 + 1, k % 2 + 3) for k in range(9))))).text()
        self.assertIn('Figure 1 shows RMSD against time for A and B, nine values each from 0 to 8 ps. Mean and standard deviation are 0.2 ± 0.1 nm for A and 0.3 ± 0.1 nm for B.', text)
        self.assertIn('RMSD (nm)\tMean', text)

    def test_what_wham_and_cpptraj_write(self):
        self.put('pmf.dat', '#Coor\t\tFree\t\t+/-\t\tProb\t\t+/-\n' + ''.join('%.2f\t%.2f\t0.02\t0.1\t0.01\n' % (k / 10, abs(k - 4)) for k in range(9)) + '#Window\t\tFree\t\t+/-\n#0\t0.0\t0.0\n')
        t = qp.load(self.at('pmf.dat')).tables[0]
        self.assertEqual((t.name, [(y.name, y.errors[0]) for y in t.ys]), ('Free energy against coordinate', [('Free energy', .02)]))         # nobody draws the probabilities
        self.put('two.dat', '#X\t\tY\t\tFree\t\tPro\n' + '\n'.join(''.join('%.1f\t%.1f\t%.2f\t0.01\n' % (a, b, (a - 2) ** 2 + (b - 2) ** 2) for b in range(5)) for a in range(5)))
        t = qp.load(self.at('two.dat')).tables[0]
        self.assertEqual((t.name, t.kind, [y.name for y in t.ys]), ('Free energy over X and Y', 'map', ['Free energy']))
        t = qp.load({'files': [self.at('pmf.dat')], 'y': 'Prob'}).tables[0]
        self.assertEqual([(y.name, y.errors[0]) for y in t.ys], [('Probability', .01)])
        self.assertEqual([c[0] for c in self.columns('Free,Bound\n1,2\n2,4\n3,1\n')], ['Free', 'Bound'])
        rows = ''.join('%8d %12.4f %12.4f\n' % (k + 1, 1 + k % 3 / 10, 2 + k % 4 / 10) for k in range(9))
        self.assertEqual([c[0] for c in self.columns('#Frame   RMSD_00001   Dis_00002\n' + rows, 'r.dat')], ['Frame', 'RMSD', 'Dis'])
        self.assertEqual([c[0] for c in self.columns('#Frame   RMSD_00001   RMSD_00002\n' + rows, 'r.dat')], ['Frame', 'RMSD 00001', 'RMSD 00002'])          # there they tell them apart

    def test_several_tables_in_one_file(self):
        """Comments divide a file where the columns change. The curves count, the lists around them wait until somebody asks."""
        see = lambda t: [(x.title, x.at[0], [c.title for c in x.columns], x.spare) for x in [t] + t.more]
        t = qp.read_table(self.put('pmf.txt', self.REPORT))
        self.assertEqual(see(t), [('s1 PMF', 9, ['xi', 'F (kcal/mol)', 'half1', 'half2'], False), ('', 4, ['s1 window', 'target', '<xi>', 'C-H'], True),
                                  ('', 16, ['s2 window', 'target', '<xi>', 'C-H'], True), ('s2 PMF', 20, ['xi', 'F (kcal/mol)', 'half1', 'half2'], False)])
        self.assertEqual((t.columns[1].values, t.columns[3].values, t.notes, t.more[2].columns[1].values), ([0., 4.1, 9.1, 5.3, 2.], [-.1, 4., None, 5.5, 1.8], [], [0., 6.4, 3.2, -4.]))
        lists = '\n'.join(x for x in self.REPORT.split('\n') if x[:1] in '#w' and 'PMF' not in x)
        self.assertEqual([(x[1], x[3]) for x in see(qp.read_table(self.put('lists.txt', lists)))], [(4, False), (10, False)])          # nothing but lists
        t = qp.read_table(self.put('two.csv', 'State,G\nR,0\nTS,17.5\n\nVariant,k\nWT,3.2\nK45A,1.0\n'))
        self.assertEqual((see(t), t.notes), ([('', 2, ['State', 'G'], False), ('', 6, ['Variant', 'k'], False)], []))
        t = qp.read_table(self.put('sum.dat', '# x a b\n1 2 3\n2 3 4\n3 4 5\n# mean of all\nmean 3 4\n'))
        self.assertEqual((t.columns[0].values, [x.at for x in t.more]), ([1., 2., 3.], [[6]]))

    def test_sections_of_one_file(self):
        """The same columns once more are another curve, and the comment above says which."""
        t = qp.read_table(self.put('a.dat', '# made-up numbers\n# x (Å)  y (kcal/mol)\n# wild type\n1 0.0\n2 5.0\n3 1.0\n\n# mutant\n1 0.0\n2 7.0\n3 -1.0\n'))
        self.assertEqual([(x.label, x.at, [c.title for c in x.columns], x.columns[1].values, x.spare) for x in [t] + t.more],
                         [('wild type', [4, 5, 6], ['x (Å)', 'y (kcal/mol)'], [0., 5., 1.], False), ('mutant', [9, 10, 11], ['x (Å)', 'y (kcal/mol)'], [0., 7., -1.], False)])

    def test_headings_and_labels(self):
        """A comment above the next rows is a heading if it has units, a sign between the names, a name of the heading before, or its place. Otherwise it says what is new about the same columns."""
        a, b, far = '1 0.0\n2 5.0\n3 1.0\n', '1 0.0\n2 7.0\n3 -1.0\n', '0 3\n60 4\n120 5\n'
        xy, cells = '# x (Å)  y (kcal/mol)\n', lambda x: x.replace(' ', ',')
        for text, want in (('# x (Å)  p (atm)\n' + a + '# t (ns)  q (K)\n' + b, ['x (Å) | p (atm)', 't (ns) | q (K)']), ('# x (Å)  p\n' + a + '# t (ns)  q\n' + b, ['x (Å) | p', 't (ns) | q']),
                           ('# time rmsd\n' + a + '# time rg\n' + b, ['time | rmsd', 'time | rg']), ('# time (ns) RMSD\n' + a + '\n\n# time (ns) Rg\n' + b, ['time (ns) | RMSD', 'time (ns) | Rg']),
                           ('# r a b\n1 2 3\n2 3 4\n3 4 5\n# r c d\n1 5 6\n2 6 7\n3 7 8\n', ['r | a | b', 'r | c | d']), ('# xi, F\n' + a + '# d, G\n' + b, ['xi | F', 'd | G']),
                           ('#! FIELDS a b\n' + a + '#! FIELDS c d\n' + b, ['a | b', 'c | d']), ('# PMF: xi F\n' + a + '# PMF of the mutant: xi F\n' + b, ['xi | F', 'xi | F']),
                           ('# time rmsd\n' + a + '# angle energy\n' + far, ['time | rmsd', 'angle | energy']), ('# time rmsd\n' + a + '\n\n# angle energy\n' + far.replace('0 3', '10 3'), ['time | rmsd', 'angle | energy']),
                           (xy + '# wild type\n' + a + '# double mutant\n' + b, ['x (Å) | y (kcal/mol) [wild type]', 'x (Å) | y (kcal/mol) [double mutant]']), ('# x y\n' + a + '# double mutant\n' + b, ['x | y', 'x | y [double mutant]']),
                           ('# wild type\n' + a + '# double mutant\n' + b, ['Column 1 | Column 2 [wild type]', 'Column 1 | Column 2 [double mutant]']), (xy + '# WT\n' + a + '# K45A\n1 0.0\n2 7.0\n', ['x (Å) | y (kcal/mol) [WT]', 'x (Å) | y (kcal/mol) [K45A]']),
                           (xy + '# wild type, replica 1\n' + a + '# mutant, replica 1\n' + b, ['x (Å) | y (kcal/mol) [wild type, replica 1]', 'x (Å) | y (kcal/mol) [mutant, replica 1]']),
                           (xy + '# WT PMF (kcal/mol)\n' + a + '# K45A PMF (kcal/mol)\n' + b, ['x (Å) | y (kcal/mol) [WT PMF (kcal/mol)]', 'x (Å) | y (kcal/mol) [K45A PMF (kcal/mol)]']),
                           (xy + '# temperature 300 (K)\n' + a + '# temperature 310 (K)\n' + b, ['x (Å) | y (kcal/mol) [temperature 300 (K)]', 'x (Å) | y (kcal/mol) [temperature 310 (K)]']),
                           ('# WT, 300 K\n' + xy + a + '# K45A, 300 K\n' + xy + b, ['x (Å) | y (kcal/mol) [WT, 300 K]', 'x (Å) | y (kcal/mol) [K45A, 300 K]']),
                           ('x (Å),y (kcal/mol)\n# WT, replica 1\n' + cells(a) + '# K45A, replica 1\n' + cells(b), ['x (Å) | y (kcal/mol) [WT, replica 1]', 'x (Å) | y (kcal/mol) [K45A, replica 1]']),
                           ('x (Å),y (kcal/mol)\n' + cells(a) + '# K45A\n' + cells(b), ['x (Å) | y (kcal/mol)', 'x (Å) | y (kcal/mol) [K45A]']), ('# barrier: 18.2 kcal/mol\n' + a, ['Column 1 | Column 2']),
                           ('# time rmsd\n' + a + '# restarted here\n3 1.0\n4 2.0\n5 3.0\n', ['time | rmsd']), ('# time rmsd\n0 1\n5 2\n10 2\n# restarted here\n9 2\n14 4\n19 5\n', ['time | rmsd'])):
            with self.subTest(text):
                t = qp.read_table(self.put('a.dat', text))
                self.assertEqual([' | '.join(c.title for c in x.columns) + ' [%s]' % x.label * bool(x.label) for x in [t] + t.more], want)

    def test_where_a_table_begins(self):
        """Names of columns end the table above them, with or without a gap, and before or after what the table is about."""
        a, b = '1,0.0\n2,5.0\n3,1.0\n', '1,0.0\n2,7.0\n3,-1.0\n'
        blanks = lambda x: x.replace(',', ' ')
        for text, want in (('x (Å),y\n' + a + 'T (K),ΔG (kJ/mol)\n' + b, [('', 2, 'x (Å) | y'), ('', 6, 'T (K) | ΔG (kJ/mol)')]), ('x y\n' + blanks(a) + 'T (K) d(C-O)_ang\n' + blanks(b), [('', 2, 'x | y'), ('', 6, 'T (K) | d(C-O) (Å)')]),
                           ('x,y\n# WT\n' + a + '\nx,y\n# K45A\n' + b, [('WT', 3, 'x | y'), ('K45A', 9, 'x | y')]), ('# WT\nx,y\n' + a + '# K45A\nx,y\n' + b, [('WT', 3, 'x | y'), ('K45A', 8, 'x | y')]),
                           ('x,y\n# set 1\n' + a + 'frame,Rg (nm)\n# set 1\n' + b, [('', 3, 'x | y'), ('', 8, 'frame | Rg (nm)')]), ('T,ΔG\n(K),(kJ/mol)\n' + a + 'r,E\n(Å),(eV)\n' + b, [('', 3, 'T (K) | ΔG (kJ/mol)'), ('', 8, 'r (Å) | E (eV)')]),
                           ('x,y\n' + a + 'x,y\n4,2.0\n5,3.0\n6,3.5\n', [('', 2, 'x | y')]), ('x,y\n' + a + 'n/a,n/a\n4,2.0\n', [('', 2, 'x | y')]), ('State,G\nR,0\nTS,failed\nP,-3\n', [('', 2, 'State | G')]),
                           ('# WT\n# x  y\n' + blanks(a) + '\n# K45A\n' + blanks(b), [('WT', 3, 'x | y'), ('K45A', 8, 'x | y')]), ('# made-up numbers\n# wild-type enzyme in water\n# x (Å)  y\n' + blanks(a) + '# K45A enzyme in water\n' + blanks(b), [('wild-type enzyme in water', 4, 'x (Å) | y'), ('K45A enzyme in water', 8, 'x (Å) | y')]),
                           ('# xi, dihedral (deg)\n' + a.replace(',', ';') + '# window, rmsd\n# s1: ring opening\n' + b.replace(',', ';'), [('', 2, 'xi | dihedral (°)'), ('', 7, 'window | rmsd')]),
                           ('# after 10 ns\n# frame  PMF (kcal/mol)\n' + blanks(a) + '# chain A\n# residue  rmsd\n' + blanks(b), [('', 3, 'frame | PMF (kcal/mol)'), ('', 8, 'residue | rmsd')]),
                           ('# r (nm), RMSD (nm)\n# after 10 ns\n' + blanks(a) + '# after 10 ns\n# angle (deg), rmsd\n' + blanks(b), [('', 3, 'r (nm) | RMSD (nm)'), ('', 8, 'angle (°) | rmsd')]),
                           ('# x | d1\n# s1: ring opening\n' + a.replace(',', ' | '), [('', 3, 'x | d1')]), ('# x  count\n# set 1\n' + a, [('', 3, 'x | count')]), ('# window, d2\n# wild-type enzyme in water\n' + a.replace(',', ' | '), [('', 3, 'window | d2')]),
                           ('# window | g(r)\n# holo\n' + a.replace(',', '\t'), [('', 3, 'window | g(r)')]), ('# x  y\n# WT\n# 20 ps per window\n' + a + '# K45A\n# 50 ps per window\n' + b, [('WT, 20 ps per window', 4, 'x | y'), ('K45A, 50 ps per window', 9, 'x | y')]),
                           ('# window 1\n# xi  F\n' + blanks(a) + '# window 2\n# xi  F\n3 1.0\n4 2.0\n5 0.5\n', [('window 1', 3, 'xi | F'), ('window 2', 8, 'xi | F')]),
                           ('# window, d2\n# replica 1\n' + a.replace(',', ' | ') + '\n# residue, rmsd\n' + b.replace(',', ' | '), [('', 3, 'window | d2'), ('', 8, 'residue | rmsd')]),
                           ('# T_(K)  E_eV\n' + blanks(a) + '# frame  rmsd\n' + blanks(b), [('', 2, 'T (K) | E (eV)'), ('', 6, 'frame | rmsd')]), ('# t (ps)  MSD (Å²)\n' + blanks(a) + '# y direction\n' + blanks(b), [('', 2, 't (ps) | MSD (Å²)'), ('y direction', 6, 't (ps) | MSD (Å²)')]),
                           ('# time rmsd\n# native state\n' + blanks(a), [('', 3, 'time | rmsd')]),
                           ('# high pressure\n# n  order\n' + blanks(a) + '#\n# low pressure\n2 5.0\n3 1.0\n4 0.0\n5 0.0\n6 3.0\n', [('high pressure', 3, 'n | order'), ('low pressure', 8, 'n | order')]),
                           ('# n  v\n# open state\n' + blanks(a), [('', 3, 'n | v')]), ('# coordinate, hbonds\n# high pressure\n' + blanks(a), [('', 3, 'coordinate | hbonds')]),
                           ('xi (Ang),F (kcal/mol),±\n1,2,.1\n2,3,.1\n3,4,.1\nr,g(r)\n1,2\n2,3\n3,4\n4,5\n5,6\n6,7\n', [('', 2, 'xi (Å) | F (kcal/mol) | ±'), ('', 6, 'r | g(r)')]),
                           (';;\nR;0;1\n# TS\nP;-3;2\n', [('', 2, 'Column 1 | Column 2 | Column 3')])):
            with self.subTest(text):
                t = qp.read_table(self.put('a.dat', text))
                self.assertEqual([(x.label, x.at[0], ' | '.join(c.title for c in x.columns)) for x in sorted([t] + t.more, key=lambda x: x.at[0])], want)

    def test_sets_divided_by_blank_lines(self):
        """gnuplot calls them data sets: the first column begins anew, and nothing says what is new. What goes on, or is a line of a map, stays together."""
        a, b, see = '1 0.0\n2 5.0\n3 1.0\n', '1 0.0\n2 7.0\n3 -1.0\n', lambda t: [(x.label, x.at[0], len(x.at), [c.title for c in x.columns]) for x in [t] + t.more]
        for text, want in ((a + '\n\n' + b, [('set 1', 1, 3, ['Column 1', 'Column 2']), ('set 2', 6, 3, ['Column 1', 'Column 2'])]), ('# x (Å)  y\n' + a + '\n' + b + '\n' + a, [('set 1', 2, 3, ['x (Å)', 'y']), ('set 2', 6, 3, ['x (Å)', 'y']), ('set 3', 10, 3, ['x (Å)', 'y'])]),
                           (('x,y\n' + a + '\n' + b).replace(' ', ','), [('set 1', 2, 3, ['x', 'y']), ('set 2', 6, 3, ['x', 'y'])]), ('# x y\n# WT\n' + a + '\n' + b + '# K45A\n' + a, [('WT, set 1', 3, 3, ['x', 'y']), ('WT, set 2', 7, 3, ['x', 'y']), ('K45A', 11, 3, ['x', 'y'])]),
                           (a + '\n4 2.0\n5 3.0\n6 1.0\n', [('', 1, 6, ['Column 1', 'Column 2'])]), (a + b, [('', 1, 6, ['Column 1', 'Column 2'])]), ('R 0.0\nTS 5.0\n\nR2 0.0\nTS2 7.0\n', [('', 1, 4, ['Column 1', 'Column 2'])]),
                           ('\n'.join(''.join('%d %d %d\n' % (x, y, x * y) for y in range(4)) for x in range(4)), [('', 1, 16, ['Column 1', 'Column 2', 'Column 3'])]), ('\n'.join(''.join('%d %d %d\n' % (x, y, x * y) for x in range(4)) for y in range(4)), [('', 1, 16, ['Column 1', 'Column 2', 'Column 3'])]),
                           ('x,y\n1,2\n2,4\n3,5\n\nDate: 2020-01-01 12:30 5\n', [('', 2, 4, ['x', 'y'])]), ('#! FIELDS time d1\n' + a + '#! FIELDS time d1\n' + b, [('set 1', 2, 3, ['time', 'd1']), ('set 2', 6, 3, ['time', 'd1'])])):
            with self.subTest(text):
                self.assertEqual(see(qp.read_table(self.put('a.dat', text))), want)

    def test_comments_between_rows(self):
        """They divide nothing as long as the columns go on."""
        grid = ''.join('# y = %d\n' % y + ''.join('%d %d %d\n' % (x, y, x * y) for x in range(5)) for y in range(5))
        for text, want in (('#! FIELDS time d1\n0 1.0\n1 1.1\n#! FIELDS time d1\n1 1.1\n2 1.3\n', [0., 1., 1., 2.]), ('#! FIELDS time d1\n0 1.0\n1 1.1\n#! FIELDS time d1\n0 1.1\n1 1.3\n', [0., 1., 0., 1.]),
                           ('# a b c\n1 2 3\n2 3 4\n# the third is missing\n3 4\n# and on it goes\n4 5 6\n', [1., 2., 3., 4.]), ('x,y\n1,2\n# 2,9 was a mistake\n3,4\n', [1., 3.]),
                           ('#1,2\n#2,3\n#3,4\n', [1., 2., 3.]), (grid, [0., 1., 2., 3., 4.] * 5)):
            with self.subTest(text):
                t = qp.read_table(self.put('a.dat', text))
                self.assertEqual((t.columns[0].values or [float(x[1:]) for x in t.columns[0].cells], t.more, t.notes), (want, [], []))

    def test_headings_in_comments(self):
        """They need not be divided like the rows, and may begin with what the table shows."""
        for line_, want in (('# CV (A), PMF (kcal/mol)', ('', 'CV (Å)', 'PMF (kcal/mol)')), ('# CV (A) PMF (kcal/mol)', ('', 'CV (Å)', 'PMF (kcal/mol)')), ('# CV (A)\tPMF (kcal/mol)', ('', 'CV (Å)', 'PMF (kcal/mol)')),
                            ('# C2-O6 | F', ('', 'C2-O6', 'F')), ('# PMF: tail angle | F kcal/mol (open end = 0, smoothed 5 deg)', ('PMF', 'tail angle', 'F (kcal/mol)')), ('# PMF: xi F', ('PMF', 'xi', 'F')),
                            ('# columns: xi F', ('', 'xi', 'F')), ('# d(O1 - H1) A | F, kcal/mol', ('', 'd(O1 - H1) (Å)', 'F (kcal/mol)')), ('# CV (Å) PMF (kcal/mol)\n# wild type', ('', 'CV (Å)', 'PMF (kcal/mol)')),
                            ('# result: 1.46 A = 0, TS 2.84 A +32.57', ('', 'Column 1', 'Column 2'))):
            with self.subTest(line_):
                t = qp.read_table(self.put('a.dat', line_ + '\n1.0 0.0\n1.5 2.0\n2.0 1.0\n'))
                self.assertEqual((t.title, *(c.title for c in t.columns)), want)

    def test_names_and_units(self):
        for text, want in (('bond (A)', ('bond', 'Å')), ('separation [A]', ('separation', 'Å')), ('RC (A)', ('RC', 'Å')), ('z (A)', ('z', 'Å')), ('Current (A)', ('Current (A)', '')), ('Chain (A)', ('Chain (A)', '')), ('charge (e)', ('charge', 'e')), ('q [e]', ('q', 'e')), ('entropy (e)', ('entropy (e)', '')),
                           ('ΔG (kcal/mol)', ('ΔG', 'kcal/mol')), ('dG_kcal_mol', ('ΔG', 'kcal/mol')), ('E [a.u.]', ('E', 'hartree')), ('d(C–H) (A)', ('d(C–H)', 'Å')), ('time_ns', ('time', 'ns')),
                           ('k (s-1)', ('k', 's⁻¹')), ('kcat/Km (M^-1 s^-1)', ('kcat/Km', 'M⁻¹ s⁻¹')), ('k / 10^-3 s-1', ('k', '10⁻³ s⁻¹')), ('ΔG (298 K)', ('ΔG (298 K)', '')), ('Protein (A)', ('Protein (A)', '')),
                           ('DLPNO-CCSD(T)', ('DLPNO-CCSD(T)', '')), ('ΔE (B3LYP)', ('ΔE (B3LYP)', '')), ('Yield, %', ('Yield', '%')), ('reaction_coordinate', ('reaction coordinate', '')), ('k_cat', ('k_cat', '')),
                           ('ddG (kJ/mol)', ('ΔΔG', 'kJ/mol')), ('Dipole (D)', ('Dipole', 'D')), ('Force (kcal mol-1 A-1)', ('Force', 'kcal mol⁻¹ Å⁻¹')), ('Distance', ('Distance', '')), ('Delta G (kJ/mol)', ('ΔG', 'kJ/mol')),
                           ('dEhyd', ('dEhyd', '')), ('Angle (deg)', ('Angle', '°')), ('F kcal/mol (first state = 0, smoothed)', ('F', 'kcal/mol')), ('ΔG (kcal/mol) (298 K)', ('ΔG (298 K)', 'kcal/mol')), ('d(O1 - H1) A', ('d(O1 - H1)', 'Å')), ('<C2-O6> Å', ('<C2-O6>', 'Å')),
                           ('RMSD A', ('RMSD A', '')), ('kcat (WT) s-1', ('kcat (WT)', 's⁻¹')), ('F half2 (smoothed)', ('F half2 (smoothed)', '')), ('Protein (1) A', ('Protein (1) A', '')), ('G (gas) (R = 0)', ('G (gas) (R = 0)', '')), ('F first 5 ps (smoothed)', ('F first 5 ps (smoothed)', '')), ('F first 5 ps', ('F first 5 ps', '')), ('run 2 (kcal/mol)', ('run 2', 'kcal/mol')), ('run 2 / kcal mol-1', ('run 2', 'kcal/mol')),
                           ('tail_deg', ('tail', '°')), ('C2-C3-C4-C5 deg', ('C2-C3-C4-C5', '°')), ('C2-O6 A', ('C2-O6', 'Å')), ('Mg–O3 (A)', ('Mg–O3', 'Å')), ('Protein-Ligand A', ('Protein-Ligand A', '')), ('X-ray (A)', ('X-ray (A)', '')), ('Area (nm2)', ('Area', 'nm²')), ('', ('', ''))):
            self.assertEqual(qp.name_and_unit(text), want)

    def test_what_is_no_table(self):
        for name, text, why in (('a.txt', 'some notes', 'a.txt holds no table: there are no columns with numbers.'), ('b.csv', '', 'b.csv holds no table: there are no columns with numbers.'),
                                ('c.csv', 'State,Note\nR,first\nP,last\n', 'c.csv holds no table: there are no columns with numbers.'), ('d.csv', b'\x00\x01\x02', 'd.csv is not a text file.'),
                                ('e.csv', '1.0\n2.0\n3.0\n', 'e.csv holds no table: there are no columns with numbers.'), ('f.csv', 'sep=;\nState;G\n', 'f.csv holds no table: there are no columns with numbers.')):
            with self.assertRaises(qp.InputError) as e:
                qp.read_table(self.put(name, text))
            self.assertEqual(str(e.exception), why)
        for text in ('# where H9 is\n w01 C2-O6 1.40:  0 / 100 / 0\n w02 C2-O6 1.50:  2 / 98 / 0\n', 'E = 1.0 kcal\nE = 2.0 kcal\nE = 3.0 kcal\n'):          # numbers between words
            with self.assertRaises(qp.InputError):
                qp.read_table(self.put('g.txt', text))
        t = qp.read_table(self.put('h.txt', '# a report\n 12 of 55 windows\nWHAM 785 steps, volume 2.84 sr (cone 2.68)\nstandard 3.1 mol\n\n window   d0  k\n w01  3.50  10\n w02  3.75  10\n w03  4.00  10\n'))
        self.assertEqual(([c.name for c in t.columns], t.at, t.more), (['window', 'd0', 'k'], [7, 8, 9], []))
        t = qp.read_table(self.put('two.xvg', '@ xaxis label "x"\n1 2\n2 3\n&\n1 4\n2 5\n&\n'))
        self.assertEqual((t.columns[1].values, t.notes), ([2., 3.], ['two.xvg holds another table from line 4 on, which was not read.']))
        t = qp.read_table(self.put('gap.csv', 'State,G\nPath A,\nR,0\n\nTS,17.5\nP,\n'))
        self.assertEqual((t.columns[0].cells, t.at), (['Path A', 'R', 'TS', 'P'], [2, 3, 5, 6]))


    def test_numbers_beyond_all_quantities(self):
        """Programs write 1e308 where a value is infinite, and 1e-320 where it is nothing."""
        self.assertEqual([qp.numeral(x) for x in ('6.022e23', '-1e99', '1e308', '-1.797E+308', '1e-90', '1e-320')], [6.022e23, -1e99, None, None, 1e-90, 0.])
        t = qp.read_table(self.put('t.csv', 'x,y\n1,2\n2,1e308\n3,4 ± 1e200\n4,5\n'))
        self.assertEqual((t.columns[1].values, t.columns[1].bad), ([2., None, None, 5.], [1, 2]))


class Workbooks(WithTables):
    """Sheets of a spreadsheet program, without the detour over CSV."""
    BOOK = {'xl/workbook.xml': '<workbook xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main" xmlns:r="http://schemas.openxmlformats.org/officeDocument/2006/relationships"><sheets>'
                               '<sheet name="Notes" sheetId="1" r:id="rId1"/><sheet name="Old" sheetId="2" state="hidden" r:id="rId2"/><sheet name="Path" sheetId="3" r:id="rId3"/></sheets></workbook>',
            'xl/_rels/workbook.xml.rels': '<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships"><Relationship Id="rId1" Target="worksheets/sheet1.xml"/>'
                                          '<Relationship Id="rId2" Target="worksheets/sheet2.xml"/><Relationship Id="rId3" Target="/xl/worksheets/sheet3.xml"/></Relationships>',
            'xl/sharedStrings.xml': '<sst xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main"><si><t>State</t></si><si><r><t>Δ</t></r><r><rPr><i/></rPr><t>G (kcal/mol)</t></r></si>'
                                    '<si><t>R</t><rPh sb="0" eb="1"><t>reading</t></rPh></si><si><t>TS "one"</t></si><si><t>only words\nhere</t></si></sst>',
            'xl/styles.xml': '<styleSheet xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main"><numFmts><numFmt numFmtId="164" formatCode="0.0%"/><numFmt numFmtId="165" formatCode="yyyy\\-mm\\-dd"/>'
                             '<numFmt numFmtId="166" formatCode="0.0&quot; steps&quot;"/></numFmts><cellStyleXfs><xf numFmtId="9"/></cellStyleXfs>'
                             '<cellXfs><xf numFmtId="0"/><xf numFmtId="164"/><xf numFmtId="165"/><xf numFmtId="166"/><xf numFmtId="20"/><xf numFmtId="22"/></cellXfs></styleSheet>',
            'xl/worksheets/sheet1.xml': '<worksheet xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main"><sheetData><row r="1"><c r="A1" t="s"><v>4</v></c></row></sheetData></worksheet>',
            'xl/worksheets/sheet2.xml': '<worksheet xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main"><sheetData><row r="1"><c r="A1"><v>1</v></c><c r="B1"><v>2</v></c></row></sheetData></worksheet>',
            'xl/worksheets/sheet3.xml': '<worksheet xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main"><sheetData>'
                                        '<row r="2"><c r="A2" t="s"><v>0</v></c><c r="B2" t="s"><v>1</v></c><c r="D2" t="inlineStr"><is><t>Yield</t></is></c><c r="E2" t="str"><f>"a"</f><v>Day</v></c></row>'
                                        '<row r="3"><c r="A3" t="s"><v>2</v></c><c r="B3"><v>0</v></c><c r="D3" s="1"><v>0.45</v></c><c r="E3" s="2"><v>45992</v></c></row>'
                                        '<row r="5"><c r="A5" t="s"><v>3</v></c><c r="B5" s="3"><f>1+1</f><v>17.899999999999999</v></c><c r="C5" t="e"><v>#DIV/0!</v></c><c r="D5" s="1"><v>0.555</v></c><c r="E5" s="5"><v>45993.5</v></c></row>'
                                        '</sheetData></worksheet>'}

    def book(self, name='book.xlsx', **changed):
        """changed: other text for a part, by the last word of its name."""
        with zipfile.ZipFile(self.at(name), 'w', zipfile.ZIP_DEFLATED) as z:
            for part, text in self.BOOK.items():
                text = changed.get(os.path.basename(part).split('.')[0], text)
                if text is not None:
                    z.writestr(part, text if isinstance(text, bytes) else '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>\n' + text)
        return self.at(name)

    def test_the_first_sheet_with_numbers(self):
        t = qp.read_table(self.book())
        self.assertEqual([(c.name, c.unit) for c in t.columns], [('State', ''), ('ΔG', 'kcal/mol'), ('Yield', '%'), ('Day', '')])
        self.assertEqual((t.columns[0].cells, t.columns[1].values, t.columns[1].decimals, t.at), (['R', 'TS "one"'], [0., 17.9], 1, [3, 5]))
        self.assertEqual((t.columns[2].values, t.columns[3].cells), ([45., 55.5], ['2025-12-01', '2025-12-02 12:00:00']))         # as the program shows them
        self.assertEqual((t.texts[1], t.notes), ('"TS ""one"""\t17.9\t#DIV/0!\t55.5%\t2025-12-02 12:00:00', []))

    def test_other_sheets_are_named(self):
        sheet = self.BOOK['xl/worksheets/sheet3.xml']
        self.assertEqual(qp.read_table(self.book(sheet1=sheet)).notes, ['book.xlsx: only the sheet "Notes" was read. The sheet "Path" holds numbers too; save it as a file of its own to use it.'])

    def test_what_other_programs_leave_out(self):
        rows = '<row><c><v>1</v></c><c><v>2.5</v></c></row><row><c><v>2</v></c><c><v>3.5</v></c></row>'
        t = qp.read_table(self.book(sheet1='<x:worksheet xmlns:x="http://purl.oclc.org/ooxml/spreadsheetml/main"><x:sheetData>%s</x:sheetData></x:worksheet>' % rows.replace('</', '</x:').replace('<r', '<x:r').replace('<c>', '<x:c>').replace('<v>', '<x:v>'),
                                    sharedStrings=None, styles=None, sheet3=self.BOOK['xl/worksheets/sheet2.xml']))
        self.assertEqual(([c.values for c in t.columns], t.at), ([[1., 2.], [2.5, 3.5]], [1, 2]))

    def test_a_workbook_gives_a_paper(self):
        d = qp.compose(qp.load(self.book()))
        self.assertIn('17.9 kcal/mol', d.text())
        self.assertIn('book.xlsx', d.text())
        p = qp.load({'folder': self.dir, 'tables': [{'file': 'book.xlsx', 'y': 'Yield'}]})
        self.assertEqual([p.tables[0].ys[0].text(k) for k in (0, 1)], ['45.0', '55.5'])
        self.put('~$book.xlsx', 'locked')                      # while the spreadsheet program has it open
        self.assertEqual((len(qp.load(self.dir).sets + qp.load(self.dir).tables), qp.load(self.dir).left), (1, []))

    def test_what_is_no_workbook(self):
        for name, data, why in (('a.xlsx', b'PK\x03\x04', 'a.xlsx cannot be read as a workbook.'), ('b.xls', b'\xd0\xcf\x11\xe0', 'b.xls is a workbook of an older kind. Save the sheet as CSV first.'),
                                ('c.ods', b'PK', 'c.ods is a workbook of another kind. Save the sheet as CSV first.'), ('d.xlsx', b'', 'd.xlsx cannot be read as a workbook.')):
            with self.assertRaises(qp.InputError) as e:
                qp.read_table(self.put(name, data))
            self.assertEqual(str(e.exception), why)
        with open(self.book(), 'rb') as f:
            whole = f.read()
        end = whole.rindex(b'PK\x05\x06')                      # a list of contents that begins before the file does
        with self.assertRaises(qp.InputError):
            qp.read_table(self.put('e.xlsx', whole[:end + 12] + b'\xff\xff\xff\x7f' + whole[end + 16:]))
        sheet = self.BOOK['xl/worksheets/sheet3.xml']
        for change, why in (({'sheet3': self.BOOK['xl/worksheets/sheet1.xml']}, 'book.xlsx holds no table: there are no columns with numbers.'), ({'workbook': None}, 'book.xlsx cannot be read as a workbook.'),
                            ({'sheet3': sheet[:300]}, 'book.xlsx cannot be read as a workbook.'), ({'sheet3': '<!DOCTYPE a [<!ENTITY b "c">]>' + sheet}, 'book.xlsx cannot be read as a workbook.'),
                            ({'sharedStrings': None}, 'book.xlsx cannot be read as a workbook.'), ({'sheet3': sheet.replace('"B3"', '"BBBBBBBB3"')}, 'book.xlsx cannot be read as a workbook.')):
            with self.assertRaises(qp.InputError) as e:
                qp.read_table(self.book(**change))
            self.assertEqual(str(e.exception), why)


class TablesOfStates(WithTables):
    """Names such as R, TS and P next to energies make an energy profile, like numbers in the JSON file."""
    PATH = 'State,ΔG (kcal/mol)\nR,0.0\nTS1,17.4\nIM,5.2\nTS2,12.8\nP,-6.1\n'

    def rows(self, p, n=0):
        return [(s.label, round(s.dE, 2)) for s in p.sets[n].states]

    def test_an_energy_profile(self):
        f = self.put('energies.csv', self.PATH)
        p = qp.load(f)
        g = p.sets[0]
        self.assertEqual((g.type, g.energy, g.unit, self.rows(p)), ('reaction', 'G', 'kcal/mol', [('R', 0), ('TS1', 17.4), ('IM', 5.2), ('TS2', 12.8), ('P', -6.1)]))
        self.assertEqual(g.states[1].dE.sources, [(f, 3, 'TS1,17.4')])
        text = qp.compose(p).text()
        self.assertIn('Gibbs energy profile\n', text)
        self.assertIn('The highest point is TS1, 17.4 kcal/mol above R.', text)
        self.assertNotIn('Computational methods', text)
        self.assertEqual((p.left, g.checks), ([], []))
        rows = [r[1:8] for r in qp.numbers(p) if r[1] == 'TS1']
        self.assertEqual(rows, [['TS1', 'dG', '17.4', 'kcal/mol', 'energies.csv', 3, 'TS1,17.4'], ['TS1', 'ΔG', '17.4', 'kcal/mol', 'energies.csv', 3, 'TS1,17.4']])

    def test_the_paper_is_in_the_unit_of_the_table(self):
        self.put('a.csv', 'Name;ΔH (kJ/mol)\nReactant;0,0\nTS;72,5\nProduct;-20,25\n')
        p = qp.load(self.at('a.csv'))
        self.assertEqual((p.sets[0].energy, p.sets[0].unit, self.rows(p)), ('H', 'kJ/mol', [('Reactant', 0), ('TS', 72.5), ('Product', -20.25)]))
        self.assertEqual(self.rows(qp.load(self.at('a.csv'), unit='kcal/mol')), [('Reactant', 0), ('TS', 17.33), ('Product', -4.84)])
        p = qp.load(self.put('b.csv', 'State,Gibbs energy\nR,0\nTS,17.4\nP,-6.1\n'))
        self.assertEqual((self.rows(p), p.sets[0].checks), ([('R', 0), ('TS', 17.4), ('P', -6.1)], ['b.csv names no unit, so the numbers were read as kcal/mol. If that is wrong, write the unit into the heading of the column, as in "G (kJ/mol)".']))

    def test_total_energies(self):
        p = qp.load(self.put('a.csv', 'state,E (hartree),G (hartree)\nR,-158.123456,-158.023456\nTS,-158.093456,-157.993456\nP,-158.133456,-158.033456\n'))
        g = p.sets[0]
        self.assertEqual((g.energy, qp.columns(g), self.rows(p)), ('G', ['E', 'G'], [('R', 0), ('TS', 18.83), ('P', -6.28)]))
        self.assertEqual(self.rows(qp.load(self.at('a.csv'), energy='E')), [('R', 0), ('TS', 18.83), ('P', -6.28)])
        p = qp.load(self.put('b.csv', 'state,E\nR,-158.123456\nTS,-158.093456\nP,-158.133456\n'))          # many decimals: hartree
        self.assertEqual((self.rows(p), p.sets[0].checks), ([('R', 0), ('TS', 18.83), ('P', -6.28)], []))

    def test_the_input_that_is_written_points_at_the_rows(self):
        f = self.put('energies.csv', self.PATH)
        p = qp.run(f, output=self.at('out'), formats=['html', 'csv'])
        spec = json.loads(self.read('out', 'paper.json'))
        self.assertEqual((spec['folder'], spec['sets'][0]['states'][:2]), ('..', [{'label': 'R', 'files': ['energies.csv#2']}, {'label': 'TS1', 'files': ['energies.csv#3']}]))
        again = qp.load(self.at('out', 'paper.json'))
        self.assertEqual((self.rows(again), again.sets[0].states[1].dE.sources, again.left), (self.rows(p), [(f, 3, 'TS1,17.4')], []))
        self.assertEqual(qp.compose(again).html(), qp.compose(p).html())
        q = qp.load(self.put('two.xvg', self.PATH.replace(',', ' ').replace('State G', '# State G') + '&\nR 0\nTS 5\n'))          # what was said about the table is said again
        self.assertEqual([x for x in q.sets[0].checks if 'another table' in x], ['two.xvg holds another table from line 7 on, which was not read.'])
        self.assertEqual(qp.compose(qp.load(dict(json.loads(qp.as_input(q, '.')), folder=self.dir))).html(), qp.compose(q).html())
        states = spec['sets'][0]['states']
        states[1]['label'] = 'TS'
        spec['sets'][0]['states'] = [states[k] for k in (0, 1, 4)]
        self.put('out/paper.json', json.dumps(spec))
        again = qp.load(self.at('out', 'paper.json'))
        self.assertEqual((self.rows(again), [(os.path.basename(l.file), l.why) for l in again.left]),
                         ([('R', 0), ('TS', 17.4), ('P', -6.1)], [('energies.csv#4', 'not in the list of states'), ('energies.csv#5', 'not in the list of states')]))

    def test_a_state_may_name_the_table_alone(self):
        """Its row is then the one with the same name, and outputs next to it still give the structure."""
        self.put('energies.csv', self.PATH)
        p = qp.load({'folder': self.dir, 'states': [{'label': 'R', 'files': 'energies.csv'}, {'label': 'TS 1', 'files': 'energies.csv'}, {'label': 'P', 'files': 'energies.csv#6'}]})
        self.assertEqual(self.rows(p), [('R', 0), ('TS 1', 17.4), ('P', -6.1)])
        gau(self.at('ts.log'), -157.9, '# opt=(ts,calcfc) freq b3lyp/6-31g(d)', chain(120), (-500., 300.), .02, .03, .01)
        p = qp.load({'folder': self.dir, 'states': [{'label': 'R', 'files': 'energies.csv'}, {'label': 'TS1', 'files': ['ts.log', 'energies.csv']}, {'label': 'P', 'files': 'energies.csv'}]})
        self.assertEqual((self.rows(p), len(p.sets[0].states[1].atoms)), ([('R', 0), ('TS1', 17.4), ('P', -6.1)], len(chain(0))))
        self.assertEqual(json.loads(qp.as_input(p, '.'))['sets'][0]['states'][1], {'label': 'TS1', 'files': ['energies.csv#3', 'ts.log']})
        for name, why in (('energies.csv#9', 'energies.csv has no numbers in line 9.'), ('energies.csv', 'energies.csv has no row called "TS9".')):
            with self.assertRaises(qp.InputError) as e:
                qp.load({'folder': self.dir, 'states': [{'label': 'R', 'files': 'energies.csv'}, {'label': 'TS9', 'files': name}]})
            self.assertEqual(str(e.exception), 'TS9: ' + why)

    def test_conformers(self):
        p = qp.load(self.put('a.csv', 'Conformer,G (kcal/mol)\n1,0.0\n2,0.8\n3,1.5\n'))
        self.assertEqual((p.sets[0].type, self.rows(p), round(p.sets[0].states[0].share, 3)), ('conformers', [('1', 0), ('2', .8), ('3', 1.5)], .747))

    def test_rows_without_a_number_are_named(self):
        p = qp.load(self.put('a.csv', 'State,G (kcal/mol)\nPath A,\nR,0\nTS,17.4\nIM,n/a\nP,-6.1\n'))
        self.assertEqual((self.rows(p), [(os.path.basename(l.file), l.why) for l in p.left]), ([('R', 0), ('TS', 17.4), ('P', -6.1)], [('a.csv#2', 'Path A has no Gibbs energy'), ('a.csv#5', 'IM has no Gibbs energy')]))

    def test_columns_without_a_place_are_named(self):
        p = qp.load(self.put('a.csv', 'State,G (kcal/mol),Dipole (D),Note\nR,0,1.2,\nTS,17.4,3.4,by hand\nP,-6.1,1.0,\n'))
        self.assertEqual(p.sets[0].checks, ['The columns Dipole and Note of a.csv are not in this paper.'])

    def test_a_name_may_come_twice(self):
        p = qp.load(self.put('a.csv', 'State,G (kcal/mol)\nR,0\nTS,17.4\nTS,18.9\nP,-6.1\n'))
        self.assertEqual(self.rows(p), [('R', 0), ('TS', 17.4), ('TS (2)', 18.9), ('P', -6.1)])


class TablesOfValues(WithTables):
    """What holds no states becomes a figure of its own: a curve, points, or one line for every name."""
    PMF = 'CV (Å),PMF (kcal/mol),err\n' + ''.join('%.2f,%.4f,%.3f\n' % (1 + k / 20, 9 * (1 - math.cos(math.pi * (k - 10) / 15)) - 2.5 * (k > 25), .1 + k / 50) for k in range(0, 51))

    def one(self, text, name='a.csv', **k):
        p = qp.load(self.put(name, text), **k)
        self.assertEqual((len(p.sets), len(p.tables)), (0, 1))
        return p.tables[0]

    def test_what_is_drawn_against_what(self):
        for text, kind, name, x, ys in (
                (self.PMF, 'line', 'PMF against CV', 'CV', ['PMF']),
                ('Time (ns),RMSD A (nm),RMSD B (nm)\n0,0.1,0.2\n1,0.2,0.3\n2,0.2,0.4\n', 'line', 'RMSD A and RMSD B against time', 'Time', ['RMSD A', 'RMSD B']),
                ('Exp,Calc\n1.0,1.2\n3.0,2.9\n2.0,2.4\n', 'points', 'Calc against Exp', 'Exp', ['Calc']),
                ('Variant,kcat (s-1),Km (mM)\nWT,12.3,4.1\nK45A,0.4,8.8\n', 'bars', 'kcat and Km by variant', 'Variant', ['kcat', 'Km']),
                ('Entry,Ligand,ΔG (kcal/mol)\n1,A6P,-8.1\n2,F6P,-7.4\n', 'bars', 'ΔG by ligand', 'Ligand', ['ΔG']),
                ('Compound,ΔG (kcal/mol)\n1,-8.1\n2,-7.4\n3,-7.0\n', 'bars', 'ΔG by compound', 'Compound', ['ΔG']),
                ('Residue,ΔE (kcal/mol)\nR150,-7.5\nP45,0.3\nE121,2.1\n', 'bars', 'ΔE by residue', 'Residue', ['ΔE']),
                ('ΔE (kcal/mol),Residue\n-7.5,R150\n0.3,P45\n', 'bars', 'ΔE by residue', 'Residue', ['ΔE']),
                ('Titles,,\nT (K),k,\n300,0.1,\n310,0.2,\n', 'line', 'Titles', 'T', ['k'])):
            with self.subTest(text[:40]):
                t = self.one(text)
                self.assertEqual((t.kind, t.name, t.x.name, [y.name for y in t.ys]), (kind, name, x, ys))

    def test_values_stay_as_they_are(self):
        """No zero is moved: a binding energy is not relative to the strongest one."""
        t = self.one('Ligand,ΔG (kcal/mol)\nA6P,-8.1\nF6P,-7.4\n')
        self.assertEqual(t.ys[0].values, [-8.1, -7.4])

    def test_errors_belong_to_their_column(self):
        for head in ('PMF (kcal/mol),error', 'PMF (kcal/mol),±', 'PMF (kcal/mol),PMF err (kcal/mol)', 'PMF (kcal/mol),err_PMF', 'PMF (kcal/mol),SD', 'PMF (kcal/mol),σ(PMF)', 'PMF (kcal/mol),PMF std. dev.'):
            t = self.one('CV,%s\n1,0,0.1\n2,5,0.3\n3,2,0.2\n' % head)
            self.assertEqual([(y.name, y.errors) for y in t.ys], [('PMF', [.1, .3, .2])], head)
        t = self.one('CV,err A,A,B,B err\n1,0.1,0,3,0.2\n2,0.3,5,1,0.4\n3,0.2,2,2,0.6\n')
        self.assertEqual([(y.name, y.errors) for y in t.ys], [('A', [.1, .3, .2]), ('B', [.2, .4, .6])])
        t = self.one('CV,PMF,deviation\n1,0,-0.1\n2,5,0.3\n3,2,0.2\n')                       # an error has no sign
        self.assertEqual([y.name for y in t.ys], ['PMF', 'deviation'])

    def test_the_text_about_a_curve(self):
        t = self.one(self.PMF, 'pmf.csv')
        d = qp.compose(qp.load(self.at('pmf.csv')))
        text = d.text()
        self.assertIn('Figure 1 shows PMF against CV for 51 values from 1.00 to 3.50 Å.', text)
        self.assertIn('The maximum at 2.25 Å lies 18.0 kcal/mol above the minimum at 1.50 Å and 20.5 kcal/mol above that at 3.00 Å.', text)
        rows = next(b for b in d.blocks if b[0] == 'tab')
        self.assertEqual((rows[3], [[qp.plain(x) for x in r] for r in rows[4]]), (['', 'CV (Å)', 'PMF (kcal/mol)'], [['Minimum', '1.50', '0.0 ± 0.3'], ['Maximum', '2.25', '18.0 ± 0.6'], ['Minimum', '3.00', '−2.5 ± 0.9']]))
        self.assertNotIn('Computational methods', text)
        self.assertEqual(d.blocks[0], ('title', 'PMF against CV'))
        top = next(x for x in d.marks if x == 18. and x.src)
        self.assertEqual((top.src.file, top.src.line, top.src.text), (self.at('pmf.csv'), 27, '2.25,18.0000,0.600'))

    def paper(self, text, name='a.csv', **k):
        """(document, its words, [(head, rows)] of its tables)"""
        d = qp.compose(qp.load(self.put(name, text), **k))
        return d, d.text(), [(b[3], [[qp.plain(x) for x in r] for r in b[4]]) for b in d.blocks if b[0] == 'tab']

    def test_curves_without_a_maximum(self):
        """A wall is no barrier, but if there is nothing else the ends say how deep the well is."""
        for text, say, rows in (
                ('r (nm),V (kJ/mol)\n0.3,40.0\n0.4,-1.5\n0.5,-4.0\n0.6,-2.0\n0.8,-0.1\n1.0,0.0\n',
                 'The minimum at 0.5 nm lies 44.0 kJ/mol below the first point at 0.3 nm and 4.0 kJ/mol below the last point at 1.0 nm.',
                 [['First point', '0.3', '40.0'], ['Minimum', '0.5', '−4.0'], ['Last point', '1.0', '0.0']]),
                ('T (K),k (s-1)\n300,0.10\n310,0.25\n320,0.60\n330,1.40\n', 'k rises from 0.10 s⁻¹ at 300 K to 1.40 s⁻¹ at 330 K.', [['First point', '300', '0.10'], ['Last point', '330', '1.40']]),
                ('d (Å),E (eV)\n2,-1.00\n1,3.00\n0,5.50\n', 'E falls from 5.50 eV at 0 Å to −1.00 eV at 2 Å.', [['First point', '0', '5.50'], ['Last point', '2', '−1.00']]),
                ('x (Å),q\n0,1.5\n1,1.5\n2,1.5\n', 'q is 1.5 throughout.', None)):
            _, words, tables = self.paper(text)
            self.assertIn(say, words)
            self.assertEqual(tables[0][1] if rows else tables[0][0][-1], rows or 'Line')

    def test_several_maxima(self):
        text = 'xi (Å),PMF (kcal/mol)\n' + '\n'.join('%g,%g' % x for x in ((-3, 9), (-2, 0), (-1.5, 12), (-1, 8), (0, 20.5), (1, -3), (2, 11))) + '\n'
        _, words, tables = self.paper(text)
        self.assertIn('The largest rise along xi is 20.5 kcal/mol, from the minimum at −2.0 Å to the maximum at 0.0 Å, and in the opposite direction 23.5 kcal/mol, from the minimum at 1.0 Å to the maximum at 0.0 Å.', words)
        self.assertEqual([r[0] for r in tables[0][1]], ['Minimum', 'Maximum', 'Minimum', 'Maximum', 'Minimum'])
        turn = 'Dihedral (deg),E (kcal/mol)\n' + ''.join('%d,%.2f\n' % (k, 1.6 * (1 + math.cos(3 * math.radians(k))) + .9 * (1 + math.cos(math.radians(k)))) for k in range(0, 361, 10))
        _, words, tables = self.paper(turn)                    # a full turn has no ends
        self.assertIn('The highest maximum, at 0°, lies 5.00 kcal/mol above the lowest minimum, at 180°.', words)
        self.assertEqual([r[:2] for r in tables[0][1]], [['Maximum', '0'], ['Minimum', '60'], ['Maximum', '120'], ['Minimum', '180'], ['Maximum', '240'], ['Minimum', '300']])

    def test_noise_is_no_maximum(self):
        text = 'CV (Å),PMF (kcal/mol),err\n' + ''.join('%.1f,%.2f,0.8\n' % (k / 10, 10 * math.sin(math.pi * k / 20) + .7 * (-1) ** k) for k in range(0, 21))
        _, words, tables = self.paper(text)
        self.assertEqual([r[0] for r in tables[0][1]], ['First point', 'Maximum', 'Last point'])
        self.assertIn('Rises and falls of less than 1.60 kcal/mol are not listed.', words)

    def test_the_text_about_a_trajectory(self):
        """Time is no reaction coordinate: the mean says more than the maxima."""
        text = 'Time (ns),RMSD A (nm),RMSD B (nm)\n' + ''.join('%g,%.3f,%.3f\n' % (k / 10, .2 + .05 * (-1) ** k, .3 + .02 * (k % 3)) for k in range(1, 1001))
        d, words, tables = self.paper(text)
        self.assertIn('Figure 1 shows RMSD A and RMSD B against time for 1000 values from 0.1 to 100.0 ns.', words)
        self.assertIn('Mean and standard deviation are 0.200 ± 0.050 nm for RMSD A and 0.320 ± 0.016 nm for RMSD B.', words)
        self.assertEqual(tables[0], (['nm', 'Mean', 'Standard deviation', 'Lowest', 'Highest'], [['RMSD A', '0.200', '0.050', '0.150', '0.250'], ['RMSD B', '0.320', '0.016', '0.300', '0.340']]))
        mean = next(x for x in d.marks if x.how.startswith('mean'))
        self.assertEqual((mean.how, [(y.src.line, y.src.text) for y in mean.parts]), ('mean of 1000 values in lines 2 to 1001', [(2, '0.1,0.150,0.320'), (1001, '100,0.250,0.320')]))

    def test_the_text_about_a_jagged_curve(self):
        """With ups and downs everywhere only the highest and the lowest value are worth a word."""
        _, words, tables = self.paper('Residue,RMSF (nm)\n' + ''.join('%d,%.3f\n' % (k, .1 + .05 * (k % 2) + .2 * (k == 40) - .04 * (k == 71)) for k in range(1, 101)))
        self.assertIn('Figure 1 shows RMSF against residue for 100 values from 1 to 100. The highest RMSF is 0.300 nm, at residue 40, and the lowest 0.100 nm, at residue 2.', words)
        self.assertEqual(tables[0], (['nm', 'Lowest', 'at Residue', 'Highest', 'at Residue'], [['RMSF', '0.100', '2', '0.300', '40']]))

    def test_the_text_about_two_curves(self):
        text = 'CV (Å),WT (kcal/mol),K45A (kcal/mol)\n1,0,0\n2,18.2,21.5\n3,-2.4,1.5\n'
        _, words, tables = self.paper(text)
        self.assertIn('For WT, the maximum at 2 Å lies 18.2 kcal/mol above the first point at 1 Å and 20.6 kcal/mol above the last point at 3 Å. For K45A, the maximum at 2 Å lies 21.5 kcal/mol above the first point '
                      'at 1 Å and 20.0 kcal/mol above the last point at 3 Å.', words)
        self.assertEqual(tables[0], (['', '', 'CV (Å)', 'kcal/mol'], [['WT', 'First point', '1', '0.0'], ['', 'Maximum', '2', '18.2'], ['', 'Last point', '3', '−2.4'],
                                                                     ['K45A', 'First point', '1', '0.0'], ['', 'Maximum', '2', '21.5'], ['', 'Last point', '3', '1.5']]))
        text = 'CV (Å),%s\n' % ','.join('run %d (kcal/mol)' % n for n in range(1, 6)) + ''.join('%d,%s\n' % (k, ','.join(str(k * (4 - k) + n) for n in range(5))) for k in range(5))
        _, words, tables = self.paper(text)                    # many curves: a row for each
        self.assertEqual((tables[0][0], tables[0][1][1]), (['kcal/mol', 'Lowest', 'at CV (Å)', 'Highest', 'at CV (Å)'], ['run 2', '1', '0', '5', '2']))
        self.assertIn('from 0 to 4 Å. The highest of all values is 8 kcal/mol (run 5, at 2 Å), and the lowest is 0 kcal/mol (run 1, at 0 Å).\n', words)

    def test_whole_numbers(self):
        """Residues and frames are counted, even if a program writes 40.0000; a length of 4.0 keeps its decimal."""
        rows = ''.join('%.4f,%.3f\n' % (k, .1 + .05 * (k % 2) + .2 * (k == 40) - .04 * (k == 71)) for k in range(1, 101))
        _, words, tables = self.paper('Residue,RMSF (nm)\n' + rows)
        self.assertIn('for 100 values from 1 to 100. The highest RMSF is 0.300 nm, at residue 40, and the lowest 0.100 nm, at residue 2.', words)
        self.assertEqual(tables[0][1], [['RMSF', '0.100', '2', '0.300', '40']])
        self.assertIn('for 100 values from 1.0 to 100.0 Å.', self.paper('Distance (Å),PMF\n' + rows.replace('.0000,', '.0,'))[1])
        self.assertIn('for 100 values from 1.5 to 100.5. ', self.paper('Residue,PMF\n' + rows.replace('.0000,', '.5,'))[1])

    def test_a_unit_in_a_row_is_not_torn(self):
        d = self.paper('Time (ps),Potential (kJ/mol),Temperature (K)\n' + ''.join('%d,%d,%d\n' % (k, -5000 + k % 3, 300 + k % 4) for k in range(9)))[0]
        self.assertIn('Potential <nobr>(kJ/mol)</nobr></td>', d.html())

    def test_names_in_sentences(self):
        """A heading begins with a capital letter, a word in a sentence does not, unless it is a name."""
        for name, word in (('Free energy', 'free energy'), ('Binding Energies', 'binding energies'), ('Gibbs energy', 'Gibbs energy'), ('PMF', 'PMF'), ('RMSD of Residue 12', 'RMSD of residue 12'), ('kcat', 'kcat'), ('Arg150', 'Arg150'), ('ΔG', 'ΔG'),
                           ('Time', 'time'), ('CV', 'CV'), ('Km', 'Km'), ('Hammett constant', 'Hammett constant'), ('First-round barrier', 'first-round barrier'), ('Final Energy', 'final energy'), ('T', 'T'), ('결합 에너지', '결합 에너지')):
            self.assertEqual(qp.in_text(name), word)
        d, words, tables = self.paper('Distance (Å),Free Energy (kcal/mol)\n1,0\n2,18\n3,-2\n')
        self.assertEqual(d.p.tables[0].name, 'Free Energy against distance')
        self.assertIn('Figure 1 shows free energy against distance for three values from 1 to 3 Å.', words)
        self.assertIn('Maxima and minima of free energy.', words)
        self.assertEqual(tables[0][0], ['', 'Distance (Å)', 'Free Energy (kcal/mol)'])
        d, words, tables = self.paper('# xi1 = d(O2-H9) - d(H9-O) | F (kcal/mol) | err = |half1 - half2| / 2\n-1.0 0.0 0.1\n0.0 9.0 0.3\n1.0 -2.0 0.2\n')          # what a name stands for is said once
        self.assertEqual((d.p.tables[0].name, d.p.tables[0].x.title, [(y.name, y.errors) for y in d.p.tables[0].ys]), ('F against xi1', 'xi1 = d(O2-H9) - d(H9-O)', [('F', [.1, .3, .2])]))
        self.assertIn('The maximum at xi1 = 0.0 lies 9.0 kcal/mol above the first point at xi1 = −1.0', words)
        words = self.paper('Variant,Rate (s-1),Yield (%)\nWT,2,80\nK45A,1,40\n')[1]
        self.assertIn('Figure 1 and Table 1 show rate and yield by variant. The highest rate is 2 s⁻¹, for WT, and the lowest 1 s⁻¹, for K45A. The highest yield is 80%, for WT', words)

    def test_many_columns(self):
        """The figure and the table show as many as they have room for, and say so."""
        names = lambda n, unit=' (kcal/mol)': ','.join('E%d%s' % (k, unit) for k in range(1, n + 1))
        rows = lambda n: ''.join('M%d,%s\n' % (r, ','.join('%.1f' % (r * k - 12) for k in range(1, n + 1))) for r in range(1, 5))
        d, words, tables = self.paper('Mutant,%s\n%s' % (names(7), rows(7)))
        self.assertIn('Figure 1 and Table 1 show E1, E2, E3, E4, E5, E6 and E7 by mutant. The highest of all values is 16.0 kcal/mol (E7, for M4), and the lowest is −11.0 kcal/mol (E1, for M1).', words)
        self.assertIn('The figure shows the first five of seven columns.', words)
        self.assertEqual(len(tables[0][0]), 8)
        d, words, tables = self.paper('Mutant,%s\n%s' % (names(40), rows(40)))
        self.assertTrue(10 < len(tables[0][0]) < 25, tables[0][0])
        self.assertIn('The first %d of 40 columns.' % (len(tables[0][0]) - 1), words)
        noted = ''.join('M%d,%s,%s\n' % (r, ','.join('1.5' for _ in range(8)), 'a remark about this row ' * 8) for r in range(3))
        self.assertEqual(len(self.paper('Mutant,%s,Remark\n%s' % (names(8), noted))[2][0][0]), 10)          # words go on in the next line
        _, words, _ = self.paper('Mutant,A (kcal/mol),B (nm),C (K),D (%%)\n%s' % rows(4))          # different units have no common lowest value
        self.assertNotIn('of all values', words)
        d, words, _ = self.paper('Time (ns),%s\n%s' % (','.join('Q%d (%s)' % (k, u) for k, u in enumerate(('nm', 'K', 'kcal/mol', '%', 'ps', 'eV', 'Å', 'M', 's-1', 'mM'))), ''.join('%d,%s\n' % (r, ','.join('%.2f' % (r % 3 + k) for k in range(10))) for r in range(9))))
        self.assertIn('The figure shows eight of ten columns.', words)

    def test_the_text_about_points(self):
        d, words, tables = self.paper('Ligand,Exp (kcal/mol),Calc (kcal/mol)\nA,-8.0,-8.4\nB,-7.0,-6.9\nC,-6.0,-7.2\nD,-9.0,-9.3\n', plot='points', x='Exp', y='Calc')
        self.assertIn('Figure 1 shows Calc against Exp for four values. The correlation coefficient is 0.91.', words)
        self.assertIn('The mean absolute difference between Calc and Exp is 0.5 kcal/mol, and the largest is 1.2 kcal/mol, for C.', words)
        self.assertEqual(tables[0], (['Ligand', 'Exp (kcal/mol)', 'Calc (kcal/mol)'], [['A', '−8.0', '−8.4'], ['B', '−7.0', '−6.9'], ['C', '−6.0', '−7.2'], ['D', '−9.0', '−9.3']]))
        _, words, tables = self.paper('Radius (Å),Charge\n1.0,2\n0.7,3\n1.6,1\n0.9,2\n')
        self.assertIn('The correlation coefficient is −0.95.', words)
        self.assertNotIn('difference', words)

    def test_the_text_about_values_by_name(self):
        d, words, tables = self.paper('Variant,kcat (s-1),kcat err,Km (mM),Source\nWT,12.3,0.4,4.1,this work\nK45A,0.4,0.1,8.8,ref 3\nS52T,5.0,,3.9,\n')
        self.assertIn('Figure 1 and Table 1 show kcat and Km by variant. The highest kcat is 12.3 s⁻¹, for WT, and the lowest 0.4 s⁻¹, for K45A. The highest Km is 8.8 mM, for K45A, and the lowest 3.9 mM, for S52T.', words)
        self.assertEqual(tables[0], (['Variant', 'kcat (s⁻¹)', 'Km (mM)', 'Source'], [['WT', '12.3 ± 0.4', '4.1', 'this work'], ['K45A', '0.4 ± 0.1', '8.8', 'ref 3'], ['S52T', '5.0', '3.9', '']]))
        _, words, _ = self.paper('Ligand,ΔG (kcal/mol)\nA6P,-8.1\nF6P,-7.4\n')
        self.assertIn('The lowest ΔG is −8.1 kcal/mol, for A6P, and the highest −7.4 kcal/mol, for F6P.', words)
        _, words, _ = self.paper('Ligand,ΔG (kcal/mol)\nA6P,-8.1\n')
        self.assertIn('ΔG of A6P is −8.1 kcal/mol.', words)

    def test_numbers_of_all_sizes_keep_the_digits_they_were_typed_with(self):
        _, words, tables = self.paper('Variant,kcat (s-1),kcat/Km (M-1 s-1),q\nWT,12.3,1200000,0.12345\nK45A,0.4,35,0.2\nS52T,5.0,8100,0.31\nE121Q,0.02,410,0.4\n')
        self.assertEqual(tables[0][1], [['WT', '12.3', '1.2 × 10⁶', '0.123'], ['K45A', '0.4', '35', '0.200'], ['S52T', '5.0', '8100', '0.310'], ['E121Q', '0.02', '410', '0.400']])
        self.assertIn('The highest kcat is 12.3 s⁻¹, for WT, and the lowest 0.02 s⁻¹, for E121Q. The highest kcat/Km is 1.2 × 10⁶ M⁻¹ s⁻¹, for WT, and the lowest 35 M⁻¹ s⁻¹, for K45A.', words)

    def test_decimals(self):
        """As typed if they are few, otherwise as many as the differences between the values ask for."""
        for head, cells, want in (('ΔG (kcal/mol)', '-8.1234 -5.4321', '−8.1 −5.4'), ('ΔG (kcal/mol)', '0.0000 0.1234 0.3567', '0.00 0.12 0.36'), ('Gap (eV)', '3.14159 5.01234', '3.14 5.01'), ('pKa', '7.761 4.2', '7.76 4.20'),
                                  ('E (hartree)', '-158.123456789 -158.223456789', '−158.123457 −158.223457'), ('E', '-158.1234567 -158.1200123', '−158.1235 −158.1200'), ('d (Å)', '123.4567 98.7654', '123.5 98.8'),
                                  ('q', '0.012345 -0.345678', '0.012 −0.346'), ('E (kJ/mol)', '-1254000.31 -1253100.77', '−1254000.31 −1253100.77'), ('E (kJ/mol)', '-1254000.3123 -1253100.7712', '−1254000 −1253101'),
                                  ('n', '3 12', '3 12'), ('k', '0.00012345 0.00054321', '1.23 × 10⁻⁴_5.43 × 10⁻⁴'), ('N', '1234567 7654321', '1.23 × 10⁶_7.65 × 10⁶')):
            cells = cells.split()
            t = self.one('Name,%s\n%s\n' % (head, '\n'.join('a%d,%s' % x for x in enumerate(cells))))
            self.assertEqual([t.ys[0].text(k) for k in range(len(cells))], want.split('_' if '_' in want else ' '), head + str(cells))

    def test_an_error_has_the_decimals_of_its_value(self):
        p = qp.load(self.put('k.csv', 'Variant,kcat (s-1),err\nWT,12.3,0.4\nE121Q,0.02,0.01\nK98A,0.02,0.004\nS52T,1200000,30000\nK45A,5,0\n'))
        rows = [b for b in qp.compose(p).blocks if b[0] == 'tab'][0][4]
        self.assertEqual([qp.plain(r[1]) for r in rows], ['12.3 ± 0.4', '0.02 ± 0.01', '0.020 ± 0.004', '(1.20 ± 0.03) × 10⁶', '5 ± 0'])
        p = qp.load(self.put('p.csv', 'CV (Å),PMF (kcal/mol),err\n1.0,0.0000,0.0312\n2.0,17.8312,0.2900\n3.0,-2.4133,0.0411\n'))
        self.assertEqual([qp.plain(r[-1]) for r in [b for b in qp.compose(p).blocks if b[0] == 'tab'][0][4]], ['0.00 ± 0.03', '17.8 ± 0.3', '−2.41 ± 0.04'])

    def test_calculated_against_measured(self):
        """Two columns that are the same quantity from two sources are compared, though the table also has names."""
        rows = ''.join('L%d,%.1f,%.1f\n' % (k, -9 + k, -9.3 + 1.1 * k) for k in range(5))
        for head in ('Ligand,Exp (kcal/mol),Calc (kcal/mol)', 'Ligand,Calc. ΔG (kcal/mol),Exptl. ΔG (kcal/mol)', '리간드,실험 (kcal/mol),계산 (kcal/mol)'):
            t = self.one(head + '\n' + rows)
            self.assertEqual((t.kind, t.x.name[0] in 'E실', len(t.ys)), ('points', True, 1), head)
        self.assertEqual(self.one('Ligand,Exp (kcal/mol),Calc (kcal/mol)\n' + rows, plot='bars').kind, 'bars')
        self.assertEqual(self.one('Ligand,ΔG (kcal/mol),ΔH (kcal/mol)\n' + rows).kind, 'bars')

    def test_columns_without_a_number_next_to_one_of_the_axis(self):
        t = self.one('a (nm),b (nm),c (nm)\n1,,5\n2,,6\n3,,8\n,4,\n')
        self.assertEqual(([y.name for y in t.ys], t.checks), (['c'], ['a.csv: no row has a number in both "a (nm)" and "b (nm)", so the column "b (nm)" was left out.']))
        with self.assertRaises(qp.InputError) as e:
            self.one('a (nm),b (nm)\n1,\n2,\n,3\n,4\n')
        self.assertEqual(str(e.exception), 'a.csv has no numbers to draw against a.')

    def test_the_text_about_huge_and_tiny_points(self):
        for size in ('e90', 'e-90'):
            self.assertIn('The correlation coefficient is 0.98.', self.paper('a,b\n3%s,3%s\n1%s,1%s\n4%s,5%s\n2%s,2%s\n' % ((size,) * 8))[1])

    def test_a_long_table_stands_in_the_supporting_information(self):
        d, words, _ = self.paper('Residue,ΔE (kcal/mol)\n' + ''.join('R%d,%.1f\n' % (k, -k / 10) for k in range(1, 61)))
        self.assertIn('Figure 1 shows ΔE by residue, and Table S1 lists the values.', words)
        self.assertEqual([(b[1], len(b[4])) for b in d.blocks if b[0] == 'tab'][0], ('S1', 60))

    def test_where_the_values_stand(self):
        """The Supporting Information says which lines of which file everything comes from."""
        _, _, tables = self.paper(self.PMF, 'pmf.csv')
        self.assertEqual(tables[-1], (['Shown in', 'File', 'Lines', 'Columns'], [['Figure 1, Table 1', 'pmf.csv', '2–52', 'CV (Å), PMF (kcal/mol), err']]))
        _, _, tables = self.paper('x (Å),y\n1,2\n2,4\n3,5\n')
        self.assertEqual(tables[1], (['x (Å)', 'y', 'Line'], [['1', '2', '2'], ['2', '4', '3'], ['3', '5', '4']]))


class TablesInTheInput(WithTables):
    """"tables" in the JSON file says what to draw, and everything around a table: names, folders, numbers, messages."""
    WT, K45A = ('CV (Å),PMF (kcal/mol),err\n1,0.0,0.1\n2,%s,0.3\n3,-2.0,0.2\n' % x for x in ('18.0', '21.5'))

    def error(self, source, **k):
        with self.assertRaises(qp.InputError) as e:
            qp.load(source, **k)
        return str(e.exception)

    def test_a_table_as_it_is_wanted(self):
        self.put('a.csv', 'step,time (ns),RMSD (nm),Rg (nm),noise\n1,0.5,0.10,1.8,0.01\n2,1.0,0.20,1.9,0.02\n3,1.5,0.15,1.7,0.01\n')
        p = qp.load({'folder': self.dir, 'tables': [{'name': 'Drift', 'file': 'a.csv', 'x': 'time', 'y': {'Backbone (Å)': 'RMSD (nm)'}, 'error': 'noise'}, {'file': 'a.csv', 'x': 2, 'y': ['rg', 3], 'plot': 'points', 'axis': 'Length'}]})
        a, b = p.tables
        self.assertEqual((a.name, a.kind, a.x.title, [(y.name, y.unit, y.errors) for y in a.ys]), ('Drift', 'line', 'time (ns)', [('Backbone', 'Å', [.01, .02, .01])]))
        self.assertEqual((b.name, b.kind, b.x.title, [(y.name, y.errors) for y in b.ys], b.axis), ('Length against time', 'points', 'time (ns)', [('Rg', None), ('RMSD', None)], 'Length'))
        self.assertIn('>Length (nm)<', qp.draw_table(b, qp.Marks()).svg)
        text = qp.compose(p).text()
        self.assertIn('Results\nDrift\nFigure 1 shows Backbone against time', text)
        self.assertIn('Length against time\nFigure 2 shows length against time for Rg and RMSD, three values each.', text)

    def test_columns_by_their_number(self):
        """A heading may be a number too. "2" is the heading if there is one, 2 is the place."""
        self.put('t.csv', 't,1,2\n0.5,10,300\n1.0,20,310\n1.5,15,320\n')
        for x, y, want in ((1, 2, ('t', '1')), ('1', '2', ('1', '2')), (1, '2', ('t', '2')), ('t', '3', ('t', '2'))):
            t = qp.load({'folder': self.dir, 'tables': [{'file': 't.csv', 'x': x, 'y': y}]}).tables[0]
            self.assertEqual((t.x.head, t.ys[0].head), want)
        self.put('u.csv', '# %,%,1\nWT,10,300\nK45A,20,310\n')
        p = qp.load(self.at('u.csv'))
        self.assertEqual(qp.compose(qp.load(dict(json.loads(qp.as_input(p, '.')), folder=self.dir))).html(), qp.compose(p).html())

    def test_mistakes_in_the_input(self):
        self.put('a.csv', self.WT)
        for d, why in (({'file': 'a.csv', 'x': 'xi'}, 'a.csv has no column "xi". It has "CV (Å)", "PMF (kcal/mol)" and "err".'), ({'file': 'b.csv'}, 'No file matches "b.csv".'),
                       ({'x': 'CV'}, 'A table needs a "file" or "columns".'), ({'file': 'a.csv', 'plot': 'pie'}, 'A table: "plot" must be one of line, points, map, bars, none, not "pie".'),
                       ({'file': 'a.csv', 'Y': 'PMF'}, 'Unknown key "Y" in a table. Did you mean "y"?'), ({'file': 'a.csv', 'y': []}, 'A table: "y" must be the heading of a column or its number, or a list of these, not [].'),
                       ({'columns': {'a': [1, 2], 'b': [1]}}, 'The columns of a table must have the same length: "a" has 2 rows, "b" has 1.'), ({'columns': [1, 2]}, 'A table: "columns" must be an object like {"CV (Å)": [1.0, 1.5], "PMF (kcal/mol)": [0.0, 3.2]}, not [1, 2].')):
            with self.subTest(why):
                self.assertEqual(self.error({'folder': self.dir, 'tables': [d]}), why)
        self.put('n.csv', 'CV,A,B\n1,2,-0.5\n2,3,0.1\n3,5,0.2\n')
        self.assertEqual(self.error({'folder': self.dir, 'tables': [{'file': 'n.csv', 'y': 'A', 'error': 'B'}]}), 'n.csv: the column "B" holds negative numbers, so it cannot be an error.')
        self.put('b.csv', 'State,Note\nR,first\n')
        self.assertEqual(self.error({'folder': self.dir, 'tables': [{'file': 'b.csv'}]}), 'b.csv holds no table: there are no columns with numbers.')
        self.assertEqual(self.error(self.at('b.csv')), 'b.csv holds no table: there are no columns with numbers.')
        self.assertEqual(self.error(self.put('c.xlsx', b'PK\x03\x04')), 'c.xlsx cannot be read as a workbook.')
        self.assertEqual(self.error(self.put('c.pdb', 'ATOM 1 2 3\nATOM 2 3 4\n')), 'c.pdb is no output of Gaussian, ORCA, NWChem, Psi4, QUICK or xTB, and no table.')

    def test_numbers_from_python(self):
        class Array(list):                                      # what numpy and pandas have in common
            def tolist(self):
                return list(self)

        class Frame:
            columns = ['CV (Å)', 'PMF (kcal/mol)']
            def to_dict(self, how):
                assert how == 'list'
                return {'CV (Å)': [1., 2., 3.], 'PMF (kcal/mol)': [0., 18., float('nan')]}

        for columns in ({'CV (Å)': [1, 2, 3], 'PMF (kcal/mol)': [0, 18., None]}, {'CV (Å)': Array([1, 2, 3]), 'PMF (kcal/mol)': Array([0, 18., None])}, Frame()):
            p = qp.load({'title': 'Mine', 'tables': [{'columns': columns}]})
            t = p.tables[0]
            self.assertEqual((t.kind, t.name, t.x.values, t.ys[0].values, t.ys[0].rows), ('line', 'PMF against CV', [1, 2, 3], [0, 18, None], [0, 1]))
            self.assertEqual(t.ys[0].num(1).src, ('input', 0, 'CV (Å) = 2, PMF (kcal/mol) = 18'))
        p = qp.run({'tables': [{'columns': {'Ligand': ['A', 'B'], 'ΔG (kcal/mol)': [-8.1, -7.4], 'err': [.2, .3]}}]}, output=self.at('out'), formats=['html'])
        self.assertEqual((p.tables[0].kind, p.tables[0].ys[0].errors), ('bars', [.2, .3]))
        text = self.read('out', 'paper.json')
        self.assertIn('"ΔG (kcal/mol)": [-8.1, -7.4]', text)
        again = qp.load(self.at('out', 'paper.json'))
        self.assertEqual(again.tables[0].ys[0].values, [-8.1, -7.4])
        line = text.split('\n').index(next(x for x in text.split('\n') if '"Ligand"' in x and '[' in x)) + 1
        self.assertEqual(again.tables[0].ys[0].num(0).src, (self.at('out', 'paper.json'), line, 'Ligand = A, ΔG (kcal/mol) = -8.1, err = 0.2'))

    def test_the_input_that_is_written_gives_the_paper_again(self):
        self.put('in/pmf.csv', self.WT)
        self.put('in/kin.csv', 'Kinetics of the variants\nVariant,kcat (s-1),kcat err,Km (mM)\nWT,12.3,0.4,4.1\nK45A,0.4,0.1,8.8\n')
        self.put('in/e.csv', TablesOfStates.PATH)
        p = qp.run(self.at('in'), output=self.at('out'), formats=['html', 'csv', 'svg'])
        self.assertEqual((len(p.sets), [t.name for t in p.tables]), (1, ['Kinetics of the variants', 'PMF against CV']))
        spec = json.loads(self.read('out', 'paper.json'))
        self.assertEqual(spec['tables'], [{'name': 'Kinetics of the variants', 'file': 'kin.csv', 'plot': 'bars', 'x': 'Variant', 'y': ['kcat (s-1)', 'Km (mM)'], 'error': ['kcat err', '']},
                                          {'name': 'PMF against CV', 'file': 'pmf.csv', 'plot': 'line', 'x': 'CV (Å)', 'y': ['PMF (kcal/mol)'], 'error': ['err']}])
        again = qp.load(self.at('out', 'paper.json'))
        self.assertEqual((qp.compose(again).html(), again.left), (qp.compose(p).html(), []))
        spec['sets'] = []
        spec['tables'] = [dict(spec['tables'][1], y=[{'Free energy': 'PMF (kcal/mol)'}], error=[])]
        self.put('out/paper.json', json.dumps(spec))
        again = qp.load(self.at('out', 'paper.json'))
        self.assertEqual([(y.title, y.errors) for y in again.tables[0].ys], [('Free energy (kcal/mol)', None)])
        self.assertEqual(([os.path.basename(f) for f in again.idle], again.left), (['e.csv', 'kin.csv'], []))
        self.assertEqual(json.loads(qp.as_input(again, '.'))['tables'][0]['y'], [{'Free energy (kcal/mol)': 'PMF (kcal/mol)'}])

    def test_curves_of_several_files_share_a_figure(self):
        """The same quantity along the same coordinate is there to be compared."""
        self.put('pmf_WT.csv', self.WT)
        self.put('pmf_K45A.csv', self.K45A)
        p = qp.load({'files': [self.at('pmf_WT.csv'), self.at('pmf_K45A.csv')]})
        self.assertEqual([(t.name, [(y.name, y.values[1], y.errors) for y in t.ys]) for t in p.tables], [('PMF against CV', [('WT', 18., [.1, .3, .2]), ('K45A', 21.5, [.1, .3, .2])])])
        d = qp.compose(p)
        self.assertIn('Figure 1 shows PMF against CV for WT and K45A, three values each from 1 to 3 Å. For WT', d.text())
        self.assertIn('For WT, the maximum at 2 Å lies 18.0 kcal/mol above the first point at 1 Å and 20.0 kcal/mol above the last point at 3 Å. For K45A, the maximum', d.text())
        self.assertIn('>PMF (kcal/mol)<', d.figures[0][0].svg)
        self.assertEqual([r[:3] for r in [b for b in d.blocks if b[0] == 'tab'][-1][4]], [['Figure 1, Table 1', 'pmf_WT.csv', '2–4'], ['Figure 1, Table 1', 'pmf_K45A.csv', '2–4']])
        spec = json.loads(qp.as_input(p, '.'))
        self.assertEqual(spec['tables'], [{'name': 'PMF against CV', 'file': {'WT': 'pmf_WT.csv', 'K45A': 'pmf_K45A.csv'}, 'plot': 'line', 'x': 'CV (Å)', 'y': ['PMF (kcal/mol)'], 'error': ['err']}])
        again = qp.load(dict(spec, folder=self.dir))
        self.assertEqual(qp.compose(again).html(), d.html())
        apart = qp.load({'folder': self.dir, 'tables': [{'file': 'pmf_WT.csv'}, {'file': 'pmf_K45A.csv'}]})
        self.assertEqual([len(t.ys) for t in apart.tables], [1, 1])
        self.put('far.csv', 'CV (Å),PMF (kcal/mol)\n101,0.0\n102,8.0\n103,2.0\n')          # another stretch of the axis
        self.put('rate.csv', 'T (K),k (s-1)\n300,0.1\n310,0.2\n')
        self.assertEqual([len(t.ys) for t in qp.load(self.dir).tables], [1, 2, 1])
        for name in ('WT', 'K45A'):
            self.put('sub/%s/pmf.csv' % name, self.WT)
        self.assertEqual([y.name for y in qp.load(self.at('sub')).tables[0].ys], ['K45A', 'WT'])
        self.assertEqual([y.name for y in qp.load({'folder': self.dir, 'tables': [{'file': 'pmf_*.csv'}]}).tables[0].ys], ['K45A', 'WT'])

    def test_several_tables_in_one_file(self):
        """Every curve gets a figure of its own. 'pmf.txt#20' is the table that line 20 belongs to."""
        self.put('pmf.txt', Tables.REPORT)
        see = lambda p: ([(t.name, t.ys[0].num(0).src.line) for t in p.tables], [os.path.basename(f) for f in p.idle])
        p = qp.load(self.at('pmf.txt'))
        self.assertEqual(see(p), ([('s1 PMF', 9), ('s2 PMF', 20)], ['pmf.txt#4', 'pmf.txt#16']))
        self.assertIn('Tables that were not used: pmf.txt#4 and pmf.txt#16. Name them in "files" to see them.', qp.report(p))
        d = qp.compose(p)
        self.assertIn('s2 PMF\nFigure 2 shows', d.text())
        self.assertEqual([r[1:3] for r in [b for b in d.blocks if b[0] == 'tab'][-1][4]], [['pmf.txt', '9–13'], ['pmf.txt', '20–23']])
        spec = json.loads(qp.as_input(p, '.'))
        self.assertEqual([t['file'] for t in spec['tables']], ['pmf.txt', 'pmf.txt#20'])
        again = qp.load(dict(spec, folder=self.dir))
        self.assertEqual((qp.compose(again).html(), again.idle), (d.html(), p.idle))
        for files, tables, want in ((['pmf.txt#20'], None, ([('s2 PMF', 20)], ['pmf.txt', 'pmf.txt#4', 'pmf.txt#16'])), (None, [{'file': 'pmf.txt#19'}], ([('s2 PMF', 20)], ['pmf.txt', 'pmf.txt#4', 'pmf.txt#16'])),
                                    (['pmf.txt#4'], [{'file': 'pmf.txt'}], ([('s1 PMF', 9), ('target, <xi>, and C-H by s1 window', 4)], ['pmf.txt#16', 'pmf.txt#20']))):
            with self.subTest((files, tables)):
                self.assertEqual(see(qp.load({'folder': self.dir, **{k: v for k, v in (('files', files), ('tables', tables)) if v}})), want)
        p = qp.load({'folder': self.dir, 'tables': [{'file': {'step 1': 'pmf.txt', 'step 2': 'pmf.txt#20'}, 'y': 'F'}]})
        self.assertEqual([[(y.name, y.values[1]) for y in t.ys] for t in p.tables], [[('step 1', 4.1), ('step 2', 6.4)]])
        self.assertEqual(json.loads(qp.as_input(p, '.'))['tables'][0]['file'], {'step 1': 'pmf.txt', 'step 2': 'pmf.txt#20'})
        self.assertEqual(self.error({'folder': self.dir, 'tables': [{'file': 'pmf.txt#99'}]}), 'pmf.txt has no table at line 99.')
        self.assertEqual(self.error({'folder': self.dir, 'files': ['pmf.txt#99']}), 'pmf.txt has no table at line 99.')

    def test_more_figures_than_a_folder_gives(self):
        """Twelve are drawn. The others are named with their line, so that each can be added."""
        for k in range(11):
            self.put('a%02d.csv' % k, 'x%d,y%d\n1,2\n2,5\n3,%d\n' % (k, k, k))
        self.put('z.csv', '# x (Å)  p (atm)\n1 0.0\n2 5.0\n3 1.0\n# t (ns)  q (K)\n1 0.0\n2 7.0\n3 1.0\n# v (V)  w (Pa)\n1 0.0\n2 9.0\n3 1.0\n')
        p = qp.load(self.dir)
        self.assertEqual(([t.name for t in p.tables][10:], [os.path.basename(f) for f in p.idle]), (['y10 against x10', 'p against x'], ['z.csv#6', 'z.csv#10']))
        spec = json.loads(qp.as_input(p, '.'))
        p = qp.load(dict(spec, folder=self.dir, files=['z.csv#10']))
        self.assertEqual(([t.name for t in p.tables][11:], [os.path.basename(f) for f in p.idle]), (['p against x', 'w against v'], ['z.csv#6']))

    def test_the_same_tables_of_several_files(self):
        """What belongs together has the same name."""
        self.put('wt/pmf.txt', Tables.REPORT)
        self.put('k45a/pmf.txt', Tables.REPORT.replace(' 9.10 ', ' 11.10 '))
        p = qp.load({'files': [self.at('wt/pmf.txt'), self.at('k45a/pmf.txt')], 'y': 'F'})
        self.assertEqual([(t.name, [(y.name, max(y.values)) for y in t.ys]) for t in p.tables], [('s1 PMF', [('wt', 9.1), ('k45a', 11.1)]), ('s2 PMF', [('wt', 6.4), ('k45a', 6.4)])])
        d, spec = qp.compose(p), json.loads(qp.as_input(p, '.'))
        self.assertEqual([t['file'] for t in spec['tables']], [{'wt': 'wt/pmf.txt', 'k45a': 'k45a/pmf.txt'}, {'wt': 'wt/pmf.txt#20', 'k45a': 'k45a/pmf.txt#20'}])
        self.assertEqual(qp.compose(qp.load(dict(spec, folder=self.dir))).html(), d.html())

    def test_sections_of_one_file_share_a_figure(self):
        self.put('a.dat', '# x (Å)  y (kcal/mol)\n# wild type\n1 0.0\n2 5.0\n3 1.0\n\n# mutant\n1 0.0\n2 7.0\n3 -1.0\n')
        p = qp.load(self.at('a.dat'))
        self.assertEqual([(t.name, [y.name for y in t.ys]) for t in p.tables], [('y against x', ['wild type', 'mutant'])])
        spec = json.loads(qp.as_input(p, '.'))
        self.assertEqual(spec['tables'][0]['file'], {'wild type': 'a.dat', 'mutant': 'a.dat#8'})
        self.assertEqual(qp.compose(qp.load(dict(spec, folder=self.dir))).html(), qp.compose(p).html())

    def test_a_short_section_shares_the_figure(self):
        """The same columns under another label in the same file belong together, wherever the values end. From two files that is a guess."""
        long_, short = ''.join('%d %d.0\n' % (x, x * x) for x in range(1, 9)), '1 1.0\n2 7.0\n'
        self.put('a.dat', '# x (Å)  y (kcal/mol)\n# WT\n' + long_ + '# K45A\n' + short)
        p = qp.load(self.at('a.dat'))
        self.assertEqual([(t.name, [(y.name, y.rows) for y in t.ys]) for t in p.tables], [('y against x', [('WT', list(range(8))), ('K45A', [0, 1])])])
        self.put('b/wt.csv', 'x (Å),y (kcal/mol)\n' + long_.replace(' ', ','))
        self.put('b/k45a.csv', 'x (Å),y (kcal/mol)\n' + short.replace(' ', ','))
        self.assertEqual([[y.name for y in t.ys] for t in qp.load(self.at('b')).tables], [['y'], ['y']])

    def test_sets_divided_by_blank_lines(self):
        self.put('scan.dat', '1 0.0\n2 5.0\n3 1.0\n\n\n1 0.0\n2 7.0\n3 -1.0\n')
        p = qp.load(self.at('scan.dat'))
        self.assertEqual([(t.kind, t.name, [y.name for y in t.ys]) for t in p.tables], [('line', 'scan', ['set 1', 'set 2'])])
        spec = json.loads(qp.as_input(p, '.'))
        self.assertEqual(spec['tables'][0]['file'], {'set 1': 'scan.dat', 'set 2': 'scan.dat#6'})
        self.assertEqual(qp.compose(qp.load(dict(spec, folder=self.dir))).html(), qp.compose(p).html())

    def test_figures_with_the_same_name(self):
        """A reader must see which is which."""
        wt, k45a = 'x (Å),y (kcal/mol)\n1,0\n2,4\n3,9\n4,16\n5,3\n6,1\n', 'x (Å),y (kcal/mol)\n1,0\n2,7\n'
        self.put('wt.csv', wt)
        self.put('k45a.csv', k45a)
        p = qp.load(self.dir)
        self.assertEqual([t.name for t in p.tables], ['y against x, k45a', 'y against x, wt'])
        self.assertIn('Figure 2. y against x, wt.', qp.compose(p).text())
        again = qp.load(dict(json.loads(qp.as_input(p, '.')), folder=self.dir))
        self.assertEqual(qp.compose(again).html(), qp.compose(p).html())
        p = qp.load({'folder': self.dir, 'tables': [{'file': 'wt.csv'}, {'file': 'k45a.csv'}, {'name': 'y against x', 'file': 'k45a.csv'}]})
        self.assertEqual([t.name for t in p.tables], ['y against x, wt', 'y against x, k45a', 'y against x'])          # what somebody wrote stays
        p = qp.load({'tables': [{'columns': {'x': [1, 2, 3], 'y': [k, 5, 6]}} for k in (1, 2)]})
        self.assertEqual([t.name for t in p.tables], ['y against x, set 1', 'y against x, set 2'])
        self.put('c/a.dat', '# x  y1  y2\n# WT\n1 0 1\n2 7 6\n3 1 1\n# K45A\n1 0 1\n2 9 8\n3 1 1\n')
        self.assertEqual([t.name for t in qp.load(self.at('c/a.dat')).tables], ['y1 and y2 against x, WT', 'y1 and y2 against x, K45A'])

    def test_two_tables_of_states_in_one_file(self):
        path = 'State,G (kcal/mol)\nR,0.0\nTS,%s\nP,-3.0\n'
        self.put('e.csv', path % '17.5' + '\n' + path % '21.0' + '\nVariant,k (s-1)\nWT,3.2\nK45A,1.0\n')
        p = qp.load(self.at('e.csv'))
        self.assertEqual(([[(s.label, s.rows['G']) for s in g.states][1] for g in p.sets], [t.name for t in p.tables], p.left, p.idle),
                         ([('TS', self.at('e.csv#3')), ('TS', self.at('e.csv#8'))], ['k by variant'], [], []))
        spec = json.loads(qp.as_input(p, '.'))
        again = qp.load(dict(spec, folder=self.dir))
        self.assertEqual((qp.compose(again).html(), again.left, again.idle), (qp.compose(p).html(), [], []))
        del spec['tables'], spec['sets'][0]
        again = qp.load(dict(spec, folder=self.dir))
        self.assertEqual(([s.G for g in again.sets for s in g.states] and len(again.sets), [l.file for l in again.left], [os.path.basename(f) for f in again.idle]), (1, [], ['e.csv', 'e.csv#12']))

    def test_what_curves_have_in_common(self):
        """The quantity of several curves stands in the text and above the table as it does at the axis, also one that was typed in."""
        self.put('pmf_WT.csv', self.WT)
        self.put('pmf_K45A.csv', self.K45A)
        table = lambda d: next((b[2], b[3]) for b in d.blocks if b[0] == 'tab')
        d = qp.compose(qp.load({'files': [self.at('pmf_WT.csv'), self.at('pmf_K45A.csv')]}))
        self.assertEqual(table(d), ('Maxima and minima of PMF for WT and K45A.', ['', '', 'CV (Å)', 'PMF (kcal/mol)']))
        two = {'columns': {'CV (Å)': [1, 2, 3], 'WT (kcal/mol)': [0, 18.2, -2.4], 'K45A (kcal/mol)': [0, 21.5, 1.5]}}
        d = qp.compose(qp.load({'tables': [two]}))
        self.assertEqual(table(d), ('Maxima and minima of WT and K45A.', ['', '', 'CV (Å)', 'kcal/mol']))
        self.assertEqual(d.p.tables[0].name, 'WT and K45A against CV')
        for axis in ('Free energy', 'Free energy (kcal/mol)'):
            d = qp.compose(qp.load({'tables': [dict(two, axis=axis)]}))
            self.assertEqual(table(d), ('Maxima and minima of free energy for WT and K45A.', ['', '', 'CV (Å)', 'Free energy (kcal/mol)']))
            self.assertEqual(d.p.tables[0].name, 'Free energy against CV')
            self.assertIn('Figure 1 shows free energy against CV for WT and K45A, three values each from 1 to 3 Å. For WT, the maximum', d.text())
        d = qp.compose(qp.load({'tables': [{'columns': {'Time (ns)': [1, 2, 3, 4], 'A (nm)': [.1, .2, .1, .2], 'B (nm)': [.3, .2, .3, .2]}, 'axis': 'RMSD'}]}))
        self.assertEqual(table(d), ('Mean, standard deviation and range of RMSD for A and B.', ['RMSD (nm)', 'Mean', 'Standard deviation', 'Lowest', 'Highest']))
        d = qp.compose(qp.load({'tables': [{'columns': {'CV (Å)': [1, 2, 3], 'PMF (kcal/mol)': [0, 18.2, -2.4]}, 'axis': 'Free energy'}]}))         # one curve has its own name
        self.assertEqual((table(d), d.p.tables[0].name), (('Maxima and minima of PMF.', ['', 'CV (Å)', 'PMF (kcal/mol)']), 'PMF against CV'))

    def test_tables_next_to_outputs(self):
        """A folder of calculations often holds tables of other things: they are named, but not used until somebody asks."""
        gau(self.at('a.log'), -158., '# opt freq b3lyp/6-31g(d)', chain(180), ZPE=.13, dH=.14, dG=.1, freqs=(300., 1500.))
        self.put('pmf.csv', self.WT)
        self.put('more.dat', '1 2\n2 3\n')
        p = qp.load(self.dir)
        self.assertEqual((len(p.sets), p.tables, p.left, p.idle), (1, [], [], [self.at('pmf.csv')]))
        self.assertIn('Tables that were not used: pmf.csv. Name them in "files" to see them.', qp.report(p))
        self.assertNotIn('pmf.csv', qp.compose(p).text())
        p = qp.load({'folder': self.dir, 'files': 'pmf.csv'})
        self.assertEqual((len(p.sets), len(p.tables), p.left, p.idle), (1, 1, [], []))
        p = qp.load({'folder': self.dir, 'tables': [{'file': 'more.dat'}]})
        self.assertEqual((len(p.sets), [t.name for t in p.tables]), (1, ['more']))

    def test_a_folder_of_tables(self):
        for k in range(30):
            self.put('t%d.csv' % k, 'a%d,b\n1,2\n2,3\n' % k)
        p = qp.load(self.dir)
        self.assertEqual((len(p.tables), len(p.idle), p.left), (12, 18, []))
        self.assertEqual(len(qp.load({'folder': self.dir, 'files': '*.csv'}).tables), 30)
        for k in range(30):
            os.remove(self.at('t%d.csv' % k))
        self.put('pmf.dat', '#Coor Free +/-\n1.0 0.0 0.1\n1.5 2.0 0.1\n')            # nothing else in there
        self.put('notes.txt', 'one two three\n')
        p = qp.load(self.dir)
        self.assertEqual(([t.name for t in p.tables], p.left), (['Free against Coor'], []))
        self.assertEqual(self.error({'folder': self.dir, 'exclude': '*.dat'}), 'No finished calculation found in %s. Left out: pmf.dat (excluded by the input)' % self.dir)
        os.remove(self.at('pmf.dat'))
        self.assertEqual(self.error(self.dir), 'The one file in %s is neither a table nor an output of Gaussian, ORCA, NWChem, Psi4, QUICK or xTB.' % self.dir)
        self.assertEqual(self.error(self.at('notes.txt')), 'notes.txt holds no table: there are no columns with numbers.')

    def test_what_is_written(self):
        self.put('pmf.csv', TablesOfValues.PMF)
        self.put('kin.csv', 'Variant,kcat (s-1),err\nWT,12.3,0.4\nK45A,0.4,0.1\n')
        self.put('md.csv', 'Time (ns),RMSD (nm)\n0,0.10\n1,0.20\n2,0.30\n')
        old = os.getcwd()
        self.addCleanup(os.chdir, old)
        os.chdir(self.dir)
        p = qp.run('pmf.csv', formats=['csv', 'html', 'svg'])
        self.assertEqual(sorted(os.listdir('pmf_paper')), ['figures', 'numbers.csv', 'paper.html', 'paper.json'])
        p = qp.load({'files': ['pmf.csv', 'kin.csv', 'md.csv']})
        rows = [r[:7] for r in qp.numbers(p)]
        self.assertEqual(rows[1:], [
            ['PMF against CV', 'minimum at 1.50 Å', 'PMF', '0.0', 'kcal/mol', 'pmf.csv', 12], ['PMF against CV', 'maximum at 2.25 Å', 'PMF', '18.0', 'kcal/mol', 'pmf.csv', 27],
            ['PMF against CV', 'minimum at 3.00 Å', 'PMF', '-2.5', 'kcal/mol', 'pmf.csv', 42],
            ['kcat by variant', 'WT', 'kcat', '12.3', 's⁻¹', 'kin.csv', 2], ['kcat by variant', 'K45A', 'kcat', '0.4', 's⁻¹', 'kin.csv', 3],
            ['RMSD against time', 'mean', 'RMSD', '0.200000', 'nm', '', ''], ['RMSD against time', 'standard deviation', 'RMSD', '0.100000', 'nm', '', ''],
            ['RMSD against time', 'lowest', 'RMSD', '0.1', 'nm', 'md.csv', 2], ['RMSD against time', 'highest', 'RMSD', '0.3', 'nm', 'md.csv', 4]])
        said = qp.report(p)
        self.put('many.csv', 'Name,E (kcal/mol)\n' + ''.join('A%d,1.0\n' % k for k in range(40)))
        self.assertTrue(qp.report(qp.load('many.csv')).endswith('  A14            1.0\n  and 25 more rows'), qp.report(qp.load('many.csv')))
        self.put('many.csv', 'Name,E (kcal/mol)\n' + ''.join('A%d,1.0\n' % k for k in range(17)))
        self.assertTrue(qp.report(qp.load('many.csv')).endswith('  A16            1.0'))
        self.assertIn('PMF against CV: 51 values\n           CV (Å)  PMF (kcal/mol)\n  Minimum    1.50       0.0 ± 0.3\n  Maximum    2.25      18.0 ± 0.6\n  Minimum    3.00      −2.5 ± 0.9\n'
                      'kcat by variant: two values\n  Variant  kcat (s⁻¹)\n  WT       12.3 ± 0.4\n  K45A      0.4 ± 0.1\nRMSD against time: three values\n  nm    Mean  Standard deviation  Lowest  Highest\n  RMSD  0.20', said)

    def test_rows_and_cells_that_cannot_be_used(self):
        p = qp.load(self.put('a.csv', 'Variant,kcat (s-1)\nWT,12.3\nK45A,<0.1\nS52T,n/a\nK98A,5.0\n'))
        self.assertEqual(p.tables[0].checks, ['a.csv, line 3: "<0.1" in the column "kcat (s-1)" is no number, so it was left out.'])

    def test_text_about_the_methods(self):
        p = qp.load(self.put('a.csv', self.WT), methods='Umbrella sampling was used.\n\nWHAM came next.')
        text = qp.compose(p).text()
        self.assertIn('Computational methods\nUmbrella sampling was used.\nWHAM came next.\nResults', text)
        self.assertEqual(json.loads(qp.as_input(p, '.'))['methods'], 'Umbrella sampling was used.\n\nWHAM came next.')

    def test_from_the_command_line(self):
        self.put('a.csv', 'n,time (ns),d (Å),e (Å)\n1,0.5,3.0,4\n2,1.0,2.5,5\n')
        with contextlib.redirect_stdout(io.StringIO()) as out:
            self.assertEqual(qp.main([self.at('a.csv'), '-x', 'time', '-y', 'e', '-y', '3', '--plot', 'points', '-o', self.at('out'), '--formats', 'html']), 0)
        self.assertIn('e and d against time: two values, two curves', out.getvalue())
        self.assertEqual(json.loads(self.read('out', 'paper.json'))['tables'], [{'name': 'e and d against time', 'file': 'a.csv', 'plot': 'points', 'x': 'time (ns)', 'y': ['e (Å)', 'd (Å)']}])
        self.put('m.csv', 'n,a,b,z\n' + ''.join('%d,%d,%d,%d\n' % (5 * i + j, i, j, i * j) for i in range(5) for j in range(5)))
        with contextlib.redirect_stdout(io.StringIO()) as out:
            self.assertEqual(qp.main([self.at('m.csv'), '-x', 'a', '-x', 'b', '-y', 'z', '-o', self.at('map'), '--formats', 'html']), 0)
        self.assertIn('z over a and b: 25 values', out.getvalue())


class FiguresOfTables(WithTables):
    """Curves, points and values by name."""

    def draw(self, text, **k):
        self.t = qp.load(self.put('a.csv', text), **k).tables[0]
        self.marks = qp.Marks()
        f = qp.draw_table(self.t, self.marks)
        self.sound(f)
        return f.svg

    def sound(self, f):
        """Nothing stands outside of the frame, and no text on another."""
        root, texts, dots = ET.fromstring(f.svg), [], []
        W, H = map(float, root.get('viewBox').split()[2:])
        self.assertEqual(W, qp.WIDE if f.wide else qp.NARROW)
        self.assertLess(H, 620)
        for e in root.iter():
            tag, size = e.tag.split('}')[-1], float(e.get('font-size', 0))
            if tag == 'text':
                word = ''.join(e.itertext())
                x, y, w = float(e.get('x')), float(e.get('y')), qp.text_width(word, size)
                left = x - {'start': 0, 'middle': w / 2, 'end': w}[e.get('text-anchor')]
                texts.append(((x - .72 * size, y - w / 2, x + .15 * size, y + w / 2) if 'rotate' in e.get('transform', '') else (left, y - .72 * size, left + w, y + .15 * size), word))
            elif tag == 'line':
                dots += [(float(e.get('x' + k)), float(e.get('y' + k))) for k in '12']
            elif tag == 'circle':
                dots += [(float(e.get('cx')) + a * float(e.get('r')), float(e.get('cy')) + b * float(e.get('r'))) for a in (-1, 1) for b in (-1, 1)]
            elif tag in ('polyline', 'polygon'):
                dots += [tuple(map(float, x.split(','))) for x in e.get('points').split()]
        for (a, b, c, d), word in texts:
            self.assertTrue(-.5 <= a and -.5 <= b and c <= W + .5 and d <= H + .5, (word, (a, b, c, d), (W, H)))
        for x, y in dots:
            self.assertTrue(-.1 <= x <= W + .1 and -.1 <= y <= H + .1, (x, y, W, H))
        for (p, v), (q, w) in itertools.combinations(texts, 2):
            self.assertFalse(p[0] < q[2] and q[0] < p[2] and p[1] < q[3] and q[1] < p[3], (v, p, w, q))
        return texts

    def test_a_curve_with_its_error(self):
        f = self.draw(TablesOfValues.PMF)
        for word in ('>CV (Å)<', '>PMF (kcal/mol)<', '>18.0<', '>−2.5<', '>0.0<'):
            self.assertIn(word, qp.clean(f))
        self.assertEqual((f.count('<polyline'), f.count('<polygon'), f.count(qp.SERIES[0]), f.count(qp.SOFT[0]), f.count('<circle')), (1, 1, 1, 1, 0))
        self.assertEqual(len(re.search('<polyline points="([^"]+)"', f)[1].split()), 51)
        self.assertEqual([x.src.line for x in self.marks], [12, 27, 42])           # a click on a number at the curve leads to its line
        few = self.draw('CV (Å),PMF (kcal/mol)\n1,0\n2,12\n3,-4\n')
        self.assertEqual(few.count('<circle'), 3)                                  # few points are shown as such

    def test_several_curves_have_a_legend(self):
        f = self.draw('CV (Å),PMF WT (kcal/mol),PMF K45A (kcal/mol)\n1,0,0\n2,18.2,21.5\n3,-2.4,1.5\n')
        for word in ('>PMF WT<', '>PMF K45A<', '>PMF (kcal/mol)<', '>CV (Å)<'):
            self.assertIn(word, f)
        self.assertIn('>nm<', self.draw('Time (ns),chain A (nm),chain B (nm)\n1,0.1,0.2\n2,0.2,0.3\n'))          # the name of the curves is not that of the quantity
        self.assertEqual([c in f for c in qp.SERIES], [True, True, False])
        head = 'CV (Å),' + ','.join('run %d (kcal/mol)' % k for k in range(1, 8))
        f = self.draw(head + ''.join('\n%d,%s' % (x, ','.join(str((x - 10) ** 2 + k) for k in range(7))) for x in range(40)))
        lines = re.findall(r'<polyline points="[^"]+" ([^>]+)/>', f)
        self.assertEqual((len(lines), len(set(lines))), (7, 7))                    # colour and dashes together tell them apart
        head = 'CV (Å),' + ','.join('run %d (kcal/mol)' % k for k in range(1, 15))
        f = self.draw(head + ''.join('\n%d,%s' % (x, ','.join(str((x - 10) ** 2 + k) for k in range(14))) for x in range(40)))
        self.assertEqual((f.count('<polyline'), '>run 1<' in f), (14, False))

    def test_another_unit_or_size_gets_a_panel(self):
        rows = ''.join('\n%d,%.3f,%.3f,%.1f,%d' % (k, .1 + k % 3 / 100, .12 + k % 4 / 100, 300 + k % 5, 50000 + k % 7) for k in range(100))
        f = self.draw('Time (ns),RMSD A (nm),RMSD B (nm),T (K),Energy' + rows)
        for word in ('>RMSD (nm)<', '>T (K)<', '>Energy<', '>RMSD A<'):
            self.assertIn(word, f)
        self.assertEqual((f.count('rotate('), f.count('>Time (ns)<'), 'width="499pt"' in f), (3, 2, True))
        f = self.draw('CV (Å),' + ','.join('window %d' % k for k in range(8)) + ''.join('\n%d,%s' % (x, ','.join('%.2f' % (x % 2 / 9 + k * (1 + (x / 9 - 1) ** 2)) for k in range(8))) for x in range(20)))
        self.assertIn('width="241pt"', f)                       # the same quantity eight times, though the first one is flat

    def test_a_long_trajectory(self):
        """Thousands of points in one line of print: the highest and the lowest of them stay."""
        v = [math.sin(k / 700) + .2 * math.sin(k * 7919) for k in range(60000)]
        f = self.draw('Time (ns),x\n' + ''.join('%.3f,%.5f\n' % (k / 100, x) for k, x in enumerate(v)))
        self.assertLess(len(f), 60000)
        few = qp.thin(list(enumerate(v)), 700)
        self.assertEqual((len(few), max(few, key=lambda p: p[1]), min(few, key=lambda p: p[1]), sorted(few)), (1400, max(enumerate(v), key=lambda p: p[1]), min(enumerate(v), key=lambda p: p[1]), few))
        self.assertEqual(qp.thin(few[:900], 700), few[:900])

    def test_points(self):
        f = self.draw('Exp (kcal/mol),Calc (kcal/mol)\n-8.0,-8.4\n-7.0,-6.9\n-6.0,-7.2\n-9.0,-9.3\n')
        self.assertEqual((f.count('<circle'), f.count('<polyline')), (4, 0))
        diagonal = [tuple(map(float, m)) for m in re.findall(r'<line x1="([\d.]+)" y1="([\d.]+)" x2="([\d.]+)" y2="([\d.]+)" stroke="%s"' % qp.HAIR, f)]
        self.assertEqual([round(abs(c - a) - abs(d - b), 1) for a, b, c, d in diagonal if a != c and b != d], [0.])         # equal values, on axes of one length
        f = self.draw('Radius (Å),Charge\n1.0,2\n0.7,3\n1.6,1\n0.9,2\n')
        self.assertNotIn(qp.HAIR, f)
        f = self.draw('x (Å),y (eV)\n' + ''.join('%.3f,%.3f\n' % (math.sin(k), math.cos(1.1 * k)) for k in range(30000)))
        self.assertLess(len(f), 400000)

    def test_values_by_name(self):
        f = self.draw('Variant,kcat (s-1),kcat err,Km (mM)\nWT,12.3,0.4,4.1\nK45A,0.4,0.1,8.8\nS52T,5.0,,3.9\n')
        for word in ('>WT<', '>K45A<', '>S52T<', '>kcat (s⁻¹)<', '>Km (mM)<', '>12.3<', '>0.4<', '>8.8<'):
            self.assertIn(word, qp.clean(f))
        self.assertEqual((f.count('<circle'), f.count(' data-k=')), (6, 6))
        self.assertEqual(f.count('stroke="%s" stroke-width="0.8"' % qp.INK), 6)                  # two errors with a cross-line at each end
        f = self.draw('Variant,kcat (s-1),kcat err\nWT,12.3,2.4\nK45A,0.02,0.01\n')          # and so on an axis of magnitudes
        self.assertEqual(f.count('stroke="%s" stroke-width="0.8"' % qp.INK), 6)
        f = self.draw('Ligand,ΔG (kcal/mol)\nA6P,-8.1\nF6P,-7.4\n')
        x = [float(x) for x in re.findall(r'<circle cx="([\d.]+)"', f)]
        self.assertGreater(x[1] - x[0], 40)                    # seen from zero, the two would look alike
        f = self.draw('Residue,ΔE (kcal/mol)\nR150,-7.5\nP45,0.3\nE121,2.1\n')
        x = [float(x) for x in re.findall(r'<circle cx="([\d.]+)"', f)]
        self.assertLess(x[0], x[1])
        f = self.draw('Substrate,kcat/Km (M-1 s-1)\nA,1200000\nB,35\nC,8100\n')          # orders of magnitude
        x = [float(x) for x in re.findall(r'<circle cx="([\d.]+)"', f)]
        self.assertGreater(x[2] - x[1], 30)
        for word in ('>10⁴<', '>1.2 × 10⁶<', '>kcat/Km (M⁻¹ s⁻¹)<'):
            self.assertIn(word, qp.clean(f))
        f = self.draw('Variant,k (s-1)\nWT,0.0000123\nK45A,0.0000041\n')
        for word in ('>12.3<', '>4.1<', '>k (10⁻⁶ s⁻¹)<'):
            self.assertIn(word, qp.clean(f))

    def test_a_few_words_above_a_wide_figure_are_not_divided(self):
        """Three lines in two columns look like a mistake."""
        page = qp.compose(qp.load(self.put('a.csv', 'Time (ns),RMSD (nm),T (K)\n' + ''.join('%d,%.2f,%d\n' % (k, .2 + k % 3 / 10, 300 + k % 5) for k in range(60))))).html()
        self.assertRegex(page, r'</div><div class="cols one">\s*<h2>Results</h2>\s*<p>[^\n]*</p>\s*</div>\s*<figure class="wide">')
        self.assertIn('.one{column-count:1}', page)
        long_ = qp.compose(qp.load(self.at('a.csv'), introduction='Many words. ' * 40)).html()
        self.assertNotIn('class="cols one"', long_)

    def test_long_lists_of_few_columns_share_the_page(self):
        names = ''.join('A%d,%.1f\n' % (k, k / 7) for k in range(60))
        page = qp.compose(qp.load(self.put('a.csv', 'Name,E (kcal/mol)\n' + names))).html()
        self.assertRegex(page, r'<div class="cols"><div class="tab long"><p class="cap"><b>Table S1\.</b>.*</table></div></div>\s*<div class="tab"><p class="cap"><b>Table S2\.')
        page = qp.compose(qp.load(self.put('a.csv', 'Name,' + ','.join('E%d (kcal/mol)' % k for k in range(6)) + '\n' + ''.join('A%d%s\n' % (k, ',%.1f' % (k / 7) * 6) for k in range(60))))).html()
        self.assertRegex(page, r'</h1>\s*<div class="tab long"><p class="cap"><b>Table S1\.')

    def test_many_names(self):
        f = self.draw('Residue,ΔE (kcal/mol)\n' + ''.join('%s%d,%.2f\n' % ('ARND'[k % 4], k + 5, 3 * math.sin(k) ** 5 - 7 * (k == 60)) for k in range(200)))
        self.assertEqual(f.count('stroke="%s"' % qp.SERIES[0]), 200)
        self.assertIn('>A65<', f)
        self.assertLessEqual(len(re.findall('>[ARND][0-9]+<', f)), 5)
        self.assertIn('>Residue<', f)

    def test_long_names_and_many_rows_take_no_time(self):
        start = time.process_time()
        self.assertEqual(qp.cut_text('a' * 20000, 7.5, 30), 'aaaaa…')
        p = qp.load(self.put('states.csv', 'State,ΔG (kcal/mol)\n' + ''.join('compound %d,%.1f\n' % (k, k % 37) for k in range(2000))))
        qp.render_html(qp.compose(p))
        self.assertLess(time.process_time() - start, 6)         # without care: a minute
        long = '#! FIELDS time d1 d2\n' + ''.join(' %.6f %.6f %.6f\n' % (k / 50, 3 + math.sin(k), k % 7) for k in range(100000))
        start = time.process_time()
        qp.render_html(qp.compose(qp.load(self.put('colvar', long))))
        self.assertLess(time.process_time() - start, 6)

    def test_no_table_is_too_long(self):
        """The paper stays small, and is made in a second or two."""
        r = random.Random(3)
        for name, text, kind in (('points', 'a (Å),b (Å),c (Å)\n' + ''.join('%.4f,%.4f,%.4f\n' % (r.random(), r.random(), k) for k in range(30000)), 'points'),
                                 ('bars', 'Residue,ΔΔG (kcal/mol),error\n' + ''.join('Arg%d,%.2f,0.1\n' % (k, r.gauss(0, 1)) for k in range(20000)), 'bars'),
                                 ('path', 'State,ΔG (kcal/mol)\nR,0\n' + ''.join('IM%d,%.2f\n' % (k % 25, r.random()) for k in range(20000)) + 'TS1,12\nP,1\n', 'bars'),
                                 ('conformers', 'Conformer,E (hartree)\n' + ''.join('c%d,%.6f\n' % (k, r.random() / 100 - 100) for k in range(4000)), None)):
            with self.subTest(name):
                file = self.put(name + '.csv', text)
                start = time.process_time()
                p = qp.load(file)
                self.assertEqual(p.tables[0].kind if p.tables else None, kind)
                page = qp.render_html(qp.compose(p))
                self.assertLess(len(qp.report(p)), 20000 if kind else 200000)
                self.assertLess(len(page), 800000 if kind else 2000000)
                self.assertLess(time.process_time() - start, 5)
                if kind:
                    self.assertIn('The first 500 of ', page)

    def test_plain_numbers_are_read_the_same_in_both_ways(self):
        for cells in (['1', '-2.5', '+3e-5', '0', '.5', '7.'], ['1', '1_000', '2'], ['1', 'nan', '3'], ['1', '1e308', '1e-320'], ['1', '٣', '−2'], ['1', '', '3']):
            t = qp.read_table(self.put('a.csv', 'x,y\n' + ''.join('%d,%s\n' % x for x in enumerate(cells))))
            self.assertEqual(t.columns[1].values, [qp.numeral(x) for x in cells])

    def test_whatever_the_numbers_are(self):
        """Scales, signs, lengths and names at random: every figure is sound."""
        for n in range(400):
            r = random.Random(n)
            rows, cols, scale, shift = r.choice((1, 2, 3, 8, 26, 60)), r.choice((1, 1, 2, 3, 5, 11)), 10 ** r.uniform(-9, 9), r.choice((0, 0, 1, -1, 50, -3000))
            name = lambda: r.choice(('E', 'ΔG', 'Free energy of the second step', '결합 자유 에너지', 'RMSD', 'a_b', 'W')) + r.choice(('', ' ' + str(r.randrange(99))))
            unit = lambda: r.choice(('', '', ' (kcal/mol)', ' (nm)', ' (M-1 s-1)', ' (%)', ' (deg)'))
            u, words = unit(), r.random() < .5
            head = ['Name' if words else name() + unit()] + [name() + str(k) + (u if r.random() < .7 else unit()) for k in range(cols)]
            first = [r.choice(('Arg%d', 'A very long name of a compound %d', '화합물 %d', '%d')) % k if words else '%.6g' % (k * scale if n % 2 else r.uniform(-1, 1) * scale) for k in range(rows)]
            text = '\n'.join([','.join(head)] + [','.join([x] + ['' if r.random() < .05 else '%.5g' % ((r.gauss(0, 1) + shift) * scale) for _ in range(cols)]) for x in first])
            with self.subTest(n):
                try:
                    self.draw(text)
                except qp.InputError as e:                     # hardly any numbers
                    self.assertRegex(str(e), 'no table|no numbers')


class Maps(WithTables):
    """A quantity over two coordinates: a colour for every place, the minima, and the lowest passes between them."""

    def surface(self, f, xs, ys, head='CV1 (Å),CV2 (Å),PMF (kcal/mol)', turned=False):
        places = [(x, y) for y in ys for x in xs] if turned else [(x, y) for x in xs for y in ys]
        rows = [(x, y, f(x, y)) for x, y in places]
        return head + '\n' + ''.join('%.1f,%.1f,%.3f\n' % r for r in rows if r[2] is not None)

    WELLS = staticmethod(lambda x, y: 10 * (x * x - 1) ** 2 + x + 1 + 8 * (y - x / 2) ** 2)       # minima at x = -1 and 1, a pass near 0
    X, Y = [k / 10 for k in range(-16, 17)], [k / 10 for k in range(-12, 13)]

    def one(self, text, name='fes.csv', **k):
        p = qp.load(self.put(name, text), **k)
        self.assertEqual((len(p.sets), len(p.tables)), (0, 1))
        return p.tables[0]

    def test_which_tables_are_maps(self):
        for turned in (False, True):
            t = self.one(self.surface(self.WELLS, self.X, self.Y, turned=turned))
            self.assertEqual((t.kind, t.name, t.x.name, t.over.name, [y.name for y in t.ys]), ('map', 'PMF over CV1 and CV2', 'CV1', 'CV2', ['PMF']))
        plumed = '#! FIELDS d1 d2 file.free der_d1 der_d2\n#! SET min_d1 0\n' + '\n'.join(''.join(' %.4f %.4f %.4f 0.1 0.2\n' % (x, y, self.WELLS(x, y)) for x in self.X) for y in self.Y)
        t = self.one(plumed, 'fes.dat')
        self.assertEqual((t.kind, [y.name for y in t.ys], len(t.ys[0].rows)), ('map', ['Free energy'], len(self.X) * len(self.Y)))
        gaps = self.one(self.surface(lambda x, y: self.WELLS(x, y) if abs(y) < 1 else None, self.X, self.Y))          # what was not visited
        self.assertEqual(gaps.kind, 'map')
        r = random.Random(5)
        for text, kind in (('x (Å),a (Å),b (Å)\n' + ''.join('%d,%d,%d\n' % (k, k % 5, k % 7) for k in range(60)), 'line'),                   # curves
                           ('calc,exp,off\n' + ''.join('%.2f,%.2f,%.2f\n' % (r.random(), r.random(), r.random()) for _ in range(60)), 'points'),
                           ('T (K),pH,rate (s-1)\n298,6,1\n298,7,2\n310,6,3\n310,7,4\n', 'points')):                                      # too few for colours
            self.assertEqual(self.one(text).kind, kind)

    def test_several_values_at_one_place_are_no_curve(self):
        dose = lambda each: 'Dose (nM),Signal\n' + ''.join('%d,%.2f\n' % (10 * k, k + .1 * n) for k in range(1, 7) for n in range(each))
        self.assertEqual([self.one(dose(n)).kind for n in (1, 2, 3)], ['line', 'points', 'points'])
        rounded = 'Time (ns),RMSD (Å)\n' + ''.join('%.1f,%.2f\n' % (k / 50, 1 + math.sin(k / 90)) for k in range(2000))        # a long run, with its times cut short
        self.assertEqual(self.one(rounded).kind, 'line')

    def test_minima_and_passes(self):
        d = qp.compose(qp.load(self.put('fes.csv', self.surface(self.WELLS, self.X, self.Y))))
        self.assertIn('Figure 1 shows PMF over CV1 and CV2 for 825 values, from −1.6 to 1.6 Å and from −1.2 to 1.2 Å. The lowest minimum, A, lies at CV1 = −1.0 Å and CV2 = −0.5 Å. '
                      'Minimum B, at CV1 = 1.0 Å and CV2 = 0.5 Å, lies 2.0 kcal/mol above A, and the lowest pass between them, at CV1 = 0.0 Å and CV2 = 0.0 Å, lies 11.0 kcal/mol above A.', d.text())
        table = next(b for b in d.blocks if b[0] == 'tab')
        self.assertEqual([qp.plain(x) for x in table[3]], ['', '', 'CV1 (Å)', 'CV2 (Å)', 'PMF (kcal/mol)'])
        self.assertEqual([[qp.plain(x) for x in r] for r in table[4]], [['A', 'Minimum', '−1.0', '−0.5', '0.0'], ['B', 'Minimum', '1.0', '0.5', '2.0'], ['', 'Pass from B to A', '0.0', '0.0', '11.0']])
        self.assertIn('Circles mark the minima, and diamonds the lowest passes.', d.text())
        square = qp.compose(qp.load(self.put('sq.csv', self.surface(self.WELLS, self.X, self.X))))
        self.assertIn(' for 1089 values, from −1.6 to 1.6 Å on both axes. ', square.text())
        both = self.surface(self.WELLS, self.X, self.Y, 'CV1 (Å),CV2 (Å),WT (kcal/mol)').splitlines()
        both = [both[0] + ',K45A (kcal/mol)'] + [x + ',' + x.rpartition(',')[2] for x in both[1:]]
        self.assertIn(' For WT, the lowest minimum, A, lies at CV1', qp.compose(qp.load(self.put('both.csv', '\n'.join(both)))).text())

    def test_an_angle_goes_around(self):
        turn = lambda a, b: 5 - 3 * math.cos(math.radians(a - 180)) - 2 * math.cos(math.radians(b))
        t = self.one(self.surface(turn, range(-180, 180, 10), range(-180, 180, 10), 'phi (deg),psi (deg),PMF (kcal/mol)'))
        self.assertEqual([len(x) for x in (t.basins, self.one(self.surface(turn, range(-180, 180, 10), range(-180, 180, 10), 'phi,psi,PMF (kcal/mol)')).basins)], [1, 2])

    def test_minima_of_the_same_depth(self):
        """The first is the one that the others are measured against, and every pass leads to a minimum in the list."""
        for low in ([(1, 1), (1, 7), (4, 4), (7, 1), (7, 7), (1, 4), (7, 4)], [(8, 8), (5, 5), (2, 2), (2, 8), (8, 2), (5, 1), (1, 5)]):
            path = self.put('a.csv', 'x (Å),y (Å),PMF (kcal/mol)\n' + ''.join('%d,%d,%s\n' % (x, y, 0 if (x, y) in low else 3 + (x * y) % 3) for x in range(10) for y in range(10)))
            p = qp.load(path)
            basins = p.tables[0].basins
            self.assertEqual((len(basins), basins[0][1:]), (5, (None, None)))
            listed_ = [k for k, *_ in basins]
            self.assertTrue(all(to in listed_[:n] for n, (_, _, to) in enumerate(basins) if n), basins)
            self.assertRegex(qp.compose(p).text(), r'The lowest minimum, A, lies at [^.]*\. Minimum B, at [^.]*, lies 0 kcal/mol above A, and the lowest pass (between them|from there to [A-E]), at ')

    def test_rough_ground_has_few_minima(self):
        r = random.Random(1)
        t = self.one(self.surface(lambda x, y: self.WELLS(x, y) + r.gauss(0, .15), self.X, self.Y))
        self.assertEqual([(round(t.x.values[k], 1), way is None) for k, way, _ in t.basins][0][1], True)
        self.assertEqual(len(t.basins), 2)

    def test_other_quantities(self):
        """Where no energy is drawn, the high values count."""
        d = qp.compose(qp.load(self.put('y.csv', self.surface(lambda x, y: 90 - 40 * x * x - 20 * y * y, self.X, self.Y, 'pH,T (K),Yield (%)'))))
        self.assertIn('The highest yield is 90.0%, at pH = 0.0 and T = 0.0 K, and the lowest', d.text())
        self.assertNotIn('Minimum', d.text())

    def test_the_picture(self):
        d = qp.compose(qp.load(self.put('fes.csv', self.surface(self.WELLS, self.X, self.Y))))
        f = d.figures[0][0].svg if hasattr(d.figures[0][0], 'svg') else ''.join(re.findall('(?s)<svg.*?</svg>', qp.render_html(d)))
        ET.fromstring(f)
        for word in ('>CV1 (Å)<', '>CV2 (Å)<', '>PMF (kcal/mol)<', '>A<', '>B<'):
            self.assertIn(word, f)
        self.assertLess(len(f), 60000)
        self.assertGreater(len(set(re.findall(r'<path fill="(#\w+)"', f))), 6)
        self.assertNotIn('nan', f)
        self.assertRegex(f, r'<path fill="none" stroke="#fff"[^>]* d="M[^"]*Z"/><rect')                # the colours lie on each other: a white line hides their rims
        steep = qp.compose(qp.load(self.put('s.csv', self.surface(lambda x, y: self.WELLS(x, y) if abs(x) < 1.55 else 5000, self.X, self.Y))))
        self.assertRegex(steep.text(), r'Values above \d+ kcal/mol have the lightest colour\.')
        gaps = qp.compose(qp.load(self.put('g.csv', self.surface(lambda x, y: self.WELLS(x, y) if x + y < 2 else None, self.X, self.Y))))
        self.assertIn('White places have no value.', gaps.text())

    def area(self, path):
        """The area inside closed lines, each counted with its direction."""
        return sum(sum(a * d - b * c for (a, b), (c, d) in zip(p, p[1:] + p[:1])) / 2 for p in path)

    def test_contours(self):
        """The outline of what lies above a level, straight between the values of neighbours."""
        at = list(range(21))
        cone = {(i, j): 10 - math.hypot(i - 10, j - 10) for i in at for j in at}
        whole, high, none = qp.contours(cone, at, at, [-99, 5, 99])
        self.assertEqual((len(whole), sorted(whole[0]), none), (1, [(0, 0), (0, 20), (20, 0), (20, 20)], []))           # the frame: only its corners
        self.assertEqual(len(high), 1)
        self.assertAlmostEqual(abs(self.area(high)), math.pi * 25, delta=1.2)
        ring = qp.contours({k: -abs(v - 5) for k, v in cone.items()}, at, at, [-2])[0]                 # a hole goes the other way around
        self.assertEqual(len(ring), 2)
        self.assertAlmostEqual(abs(self.area(ring)), math.pi * (49 - 9), delta=2)
        for middle, n in ((1, 1), (-1, 2)):                                                             # two high corners: joined if the middle is high
            self.assertEqual(len(qp.contours({(0, 0): 3 + middle, (1, 1): 3 + middle, (0, 1): -3, (1, 0): -3}, [0, 1], [0, 1], [0])[0]), n)
        part = {k: v for k, v in cone.items() if not (4 < k[0] < 16 and 4 < k[1] < 16)}                # no values in the middle
        self.assertAlmostEqual(abs(self.area(qp.contours(part, at, at, [-99])[0])), 400 - 144)
        self.assertEqual(qp.contours({(0, 0): 1., (2, 2): 1.}, at, at, [0]), [[]])

    def test_a_coarse_map_has_a_square_with_its_value_for_every_place(self):
        dose = 'Drug A (µM),Drug B (µM),Viability (%)\n' + ''.join('%g,%g,%.1f\n' % (a, b, 100 / (1 + a / 20 + b / 8)) for a in (0, 1, 3, 10, 30, 100) for b in (0, .5, 3, 10, 30))
        d = qp.compose(qp.load(self.put('dose.csv', dose)))
        f = d.figures[0][0].svg
        at = {w: (float(x), float(y)) for x, y, w in re.findall(r'<text x="([\d.]+)" y="([\d.]+)" font-size="7" text-anchor="middle"[^>]*><tspan data-k="\d+">([\d.]+)<', f)}
        self.assertEqual((len(at), at['100.0']), (len(set(re.findall(r',([\d.]+)\n', dose))), (min(x for x, _ in at.values()), max(y for _, y in at.values()))))
        for k, n in ((0, 6), (1, 5)):                                       # 0, 1, 3, 10, 30, and 100 have the same room
            places = sorted({x[k] for x in at.values()})
            self.assertEqual(len(places), n)
            self.assertLess(max(b - a for a, b in zip(places, places[1:])) - min(b - a for a, b in zip(places, places[1:])), .3)
        for word in ('0', '0.5', '1', '3', '10', '30', '100'):
            self.assertIn('>%s</text>' % word, f)
        self.assertIn('The highest viability is 100.0%', d.text())

    def test_a_number_of_nines_stands_for_no_value(self):
        p = qp.load(self.put('wham.csv', self.surface(lambda x, y: self.WELLS(x, y) if x + y < 2 else 9999999, self.X, self.Y)))
        y = p.tables[0].ys[0]
        self.assertLess(max(y.values[k] for k in y.rows), 1000)
        self.assertLess(len(y.rows), 825)
        self.assertIn('wham.csv: "9999999.000" in the column "PMF (kcal/mol)" stands for no value.', p.tables[0].checks)
        many = self.one('CV (Å),Count\n1,99999\n2,99998\n3,54321\n4,99999\n')
        self.assertEqual(many.ys[0].values[0], 99999)

    def test_a_title_of_an_axis_with_its_unit(self):
        for name in 'ab':
            self.put(name + '.csv', 'CV (Å),PMF (kcal/mol)\n1,0\n2,8\n3,1\n')
            self.put(name + '2.csv', self.surface(self.WELLS, self.X, self.Y))
        for files in (['a.csv', 'b.csv'], ['a2.csv', 'b2.csv']):
            for typed, shown in (('Free energy', 'Free energy (kcal/mol)'), ('Free energy (kcal/mol)', 'Free energy (kcal/mol)'), ('ΔG / kJ/mol', 'ΔG (kJ/mol)')):
                p = qp.load({'folder': self.dir, 'tables': [{'file': files, 'axis': typed}]})
                d = qp.compose(p)
                self.assertIn('>%s</text>' % shown, d.figures[0][0].svg)
                self.assertIn('Figure 1 shows %s ' % ('ΔG' if 'G' in typed else 'free energy'), d.text())
                self.assertEqual(json.loads(qp.as_input(p, self.dir))['tables'][0]['axis'], typed)
        both = self.put('both.dat', '# WT\n# x  y\n1 0.0\n2 5.0\n3 1.0\n# K45A\n# x  y\n1 0.0\n2 7.0\n3 -1.0\n')          # one figure for two parts of a file
        p = qp.load(both, axis='Free energy (kJ/mol)')
        self.assertEqual([(t.axis, len(t.ys)) for t in p.tables], [('Free energy', 2)])
        self.assertEqual(json.loads(qp.as_input(p, self.dir))['tables'][0]['axis'], 'Free energy (kJ/mol)')

    def test_the_title_of_several_figures(self):
        self.put('a.csv', 'CV (Å),Wild type (kcal/mol),Mutant (kcal/mol)\n1,0,0\n2,8,9\n3,1,2\n')
        self.put('b.csv', self.surface(self.WELLS, self.X, self.Y, 'd(C–H) (Å),d(O–H) (Å),PMF (kcal/mol)'))
        d = qp.compose(qp.load(self.dir))
        self.assertTrue(d.text().startswith('Wild type and mutant against CV; PMF over d(C–H) and d(O–H)\n'), d.text()[:200])
        self.assertIn('Figure 1 shows wild type and mutant against CV', d.text())
        self.assertIn('PMF over <nobr>d(C–H)</nobr> and <nobr>d(O–H)</nobr></h1>', d.html())
        for k in range(3):
            self.put('c%d.csv' % k, 'Name,Q%d and more\na,1\nb,2\n' % k)
        self.assertTrue(qp.compose(qp.load(self.dir)).text().startswith('Wild type and mutant against CV; PMF over d(C–H) and d(O–H); and three more\n'))
        for x in 'ab':
            os.remove(self.at(x + '.csv'))
        for k in range(3):
            self.put('c%d.csv' % k, 'Name,Q%d\na,1\nb,2\n' % k)
        self.assertEqual(qp.compose(qp.load(self.dir)).text().splitlines()[0], 'Q0 by name, Q1 by name, and Q2 by name')

    def test_the_numbers_of_a_map(self):
        """The spreadsheet has every number of the text, with the line it was read from."""
        self.put('wt.csv', self.surface(self.WELLS, self.X, self.Y))
        p = qp.load(self.dir)
        rows = list(qp.numbers(p))[1:]
        self.assertEqual([r[:3] + r[4:6] for r in rows], [['PMF over CV1 and CV2', x, 'PMF', 'kcal/mol', 'wt.csv'] for x in (
            'minimum A at CV1 = −1.0 Å and CV2 = −0.5 Å', 'minimum B at CV1 = 1.0 Å and CV2 = 0.5 Å', 'pass from B to A at CV1 = 0.0 Å and CV2 = 0.0 Å')])
        y = p.tables[0].ys[0]
        self.assertEqual([(float(r[3]), r[6]) for r in rows], [(y.values[k], y.table.at[k]) for k in (y.basins[0][0], y.basins[1][0], y.basins[1][1])])
        self.put('k45a.csv', self.surface(self.WELLS, self.X, self.Y))
        self.assertEqual([r[1] for r in qp.numbers(qp.load(self.dir))][1:5:3], ['k45a, minimum A at CV1 = −1.0 Å and CV2 = −0.5 Å', 'wt, minimum A at CV1 = −1.0 Å and CV2 = −0.5 Å'])
        rows = list(qp.numbers(qp.load({'tables': [{'columns': {'T (K)': [300, 300, 300, 300, 310, 310, 310, 310, 320, 320, 320, 320, 330, 330, 330, 330], 'pH': [5, 6, 7, 8] * 4, 'Yield (%)': [11, 25, 31, 9, 22, 47, 63, 18, 30, 70, 88, 26, 21, 44, 59, 15]}}]})))
        self.assertEqual([r[1:4] for r in rows[1:]], [['highest at T = 320 K and pH = 7', 'Yield', '88.0'], ['lowest at T = 300 K and pH = 8', 'Yield', '9.0']])

    def test_two_maps_side_by_side(self):
        for name, more in (('wt', 0), ('k45a', 3)):
            self.put(name + '.csv', self.surface(lambda x, y: self.WELLS(x, y) + more * x, self.X, self.Y))
        p = qp.load(self.dir)
        t = p.tables[0]
        self.assertEqual((len(p.tables), t.kind, t.name, [y.name for y in t.ys]), (1, 'map', 'PMF over CV1 and CV2', ['k45a', 'wt']))
        d = qp.compose(p)
        self.assertIn('Figure 1 shows PMF over CV1 and CV2 for k45a and wt, 825 values each, from −1.6 to 1.6 Å and from −1.2 to 1.2 Å. For k45a, the lowest minimum, A, lies at ', d.text())
        self.assertEqual([(b[2], b[3]) for b in d.blocks if b[0] == 'tab'][0], ('Minima of PMF for k45a and wt, and the lowest passes between them.', ['', '', '', 'CV1 (Å)', 'CV2 (Å)', 'PMF (kcal/mol)']))
        f, wide = d.figures[0][0].svg, d.figures[0][0].wide
        self.assertTrue(wide)
        for word, n in (('k45a', 1), ('wt', 1), ('PMF (kcal/mol)', 2), ('CV1 (Å)', 2)):
            self.assertEqual(f.count('>%s</text>' % word), n, word)
        bars = [re.findall(r'font-size="7.5" text-anchor="start">([^<]+)<', x) for x in (f[:len(f) // 2], f[len(f) // 2:])]
        self.assertEqual(bars[0], bars[1])                              # one scale for both
        self.assertEqual(len(re.findall('Values[^.]*have the lightest colour', d.text())), 1)
        entry = json.loads(qp.as_input(p, self.dir))['tables'][0]
        self.assertEqual((entry['file'], entry['x'], entry['plot']), ({'k45a': 'k45a.csv', 'wt': 'wt.csv'}, ['CV1 (Å)', 'CV2 (Å)'], 'map'))
        named = qp.load({'folder': self.dir, 'tables': [{'file': {'WT': 'wt.csv', 'K45A': 'k45a.csv'}, 'name': 'Two enzymes'}]}).tables
        self.assertEqual([(x.name, x.kind, [y.name for y in x.ys]) for x in named], [('Two enzymes', 'map', ['WT', 'K45A'])])
        self.put('far.csv', self.surface(self.WELLS, [x + 9 for x in self.X], self.Y))                  # other places
        self.assertEqual([len(x.parts) for x in qp.load(self.dir).tables], [1, 2])
        self.put('line.csv', 'CV1 (Å),PMF (kcal/mol)\n1,2\n2,4\n3,1\n')
        with self.assertRaises(qp.InputError) as e:
            qp.load({'folder': self.dir, 'tables': [{'file': ['wt.csv', 'line.csv']}]})
        self.assertIn('Several files can only share a figure', str(e.exception))

    def test_the_input(self):
        text = self.surface(self.WELLS, self.X, self.Y)
        p = qp.load(self.put('fes.csv', text))
        entry = json.loads(qp.as_input(p, self.dir))['tables'][0]
        self.assertEqual(entry, {'name': 'PMF over CV1 and CV2', 'file': 'fes.csv', 'plot': 'map', 'x': ['CV1 (Å)', 'CV2 (Å)'], 'y': ['PMF (kcal/mol)']})
        again = qp.load({'folder': self.dir, 'tables': [entry]})
        self.assertEqual(qp.render_html(qp.compose(again)).partition('<body')[2], qp.render_html(qp.compose(p)).partition('<body')[2])
        t = qp.load({'folder': self.dir, 'tables': [{'file': 'fes.csv', 'x': ['CV2', {'ξ (Å)': 'CV1'}]}]}).tables[0]
        self.assertEqual((t.kind, t.x.name, t.over.name, t.name), ('map', 'CV2', 'ξ', 'PMF over CV2 and ξ'))
        self.assertEqual(qp.load({'folder': self.dir, 'tables': [{'file': 'fes.csv', 'plot': 'points'}]}).tables[0].kind, 'points')
        self.put('few.csv', 'a,b,c\n1,1,2\n2,3,4\n3,2,5\n')
        for d, why in (({'file': 'few.csv', 'plot': 'map'}, 'few.csv: a map needs a value for most pairs of "a" and "b".'), ({'file': 'few.csv', 'plot': 'map', 'x': 'c', 'y': 'a'}, 'few.csv: a map needs a value for most pairs of "c" and "b".'),
                       ({'file': 'fes.csv', 'x': ['CV1', 'CV2', 'PMF']}, 'A table: "x" must be the heading of a column or its number, or a list of two for a map, not ["CV1", "CV2", "PMF"].'),
                       ({'file': 'fes.csv', 'x': ['CV1', 'CV2'], 'plot': 'line'}, 'fes.csv: "plot": "line" has one column for "x", not two.')):
            with self.subTest(why), self.assertRaises(qp.InputError) as e:
                qp.load({'folder': self.dir, 'tables': [d]})
            self.assertEqual(str(e.exception), why)


class Examples(Folder):
    """The folders and files in examples/ and the calls shown in the README."""

    def load(self, name):
        p = qp.load(os.path.join(HERE, '..', 'examples', name))
        self.assertEqual((len(p.sets), p.left), (1, []))
        return p, [(s.label, round(float(s.dE), 1)) for s in p.sets[0].states]

    def test_reaction_from_the_folder_and_from_the_input_file(self):
        for name, first, title in (('diels-alder', 'butadiene + ethylene', 'Gibbs energy profile of C6H10'),
                                   ('diels-alder.json', 'Reactants', 'Diels–Alder reaction of butadiene and ethylene')):
            p, got = self.load(name)
            self.assertEqual(got[0], (first, 0.))
            self.assertEqual([(a.lower(), b) for a, b in got[1:]], [('ts', 30.0), ('cyclohexene', -29.8)])
            picture = next(f.svg for f in qp.figures(p.sets[0]) if f.kind == 'structures')
            self.assertEqual(picture.count('stroke-dasharray'), 2)     # the two bonds that form
            self.assertTrue(qp.compose(p).text().startswith(title + '\n'))

    def test_every_number_knows_the_lines_it_comes_from(self):
        reactants, ts, _ = self.load('diels-alder')[0].sets[0].states
        self.assertEqual([(os.path.basename(x.file), x.line) for x in ts.E.sources], [('TS.out.gz', 42831)])
        found = ts.dE.sources
        self.assertEqual({os.path.basename(x.file) for x in found}, {'TS.out.gz', 'butadiene.out.gz', 'ethylene.out.gz'})
        for file, line, text in found:
            with gzip.open(file, 'rt', encoding='utf-8') as f:
                self.assertEqual(' '.join(f.read().splitlines()[line - 1].split()), ' '.join(text.split()))

    def test_the_finished_paper_is_what_the_program_writes(self):
        examples = os.path.join(HERE, '..', 'examples')
        qp.run(os.path.join(examples, 'diels-alder'), output=self.at('out'), formats=['html', 'csv', 'xyz', 'svg'])
        def text(*path):
            with open(os.path.join(*path), encoding='utf-8-sig') as f:
                return f.read()
        for name in ('paper.html', 'numbers.csv', 'structures.xyz', 'figures/Figure_1.svg', 'figures/Figure_2.svg'):
            self.assertTrue(text(examples, 'diels-alder_paper', name) == text(self.dir, 'out', name),
                            name + ' has changed. In examples/, run: python3 ../qm2paper.py diels-alder')
        for name in ('paper.pdf', 'paper.docx', 'paper.json'):
            self.assertTrue(os.path.exists(os.path.join(examples, 'diels-alder_paper', name)), name)

    def test_lengths_stand_clear_of_the_atoms(self):
        picture = next(f.svg for f in qp.figures(self.load('diels-alder')[0].sets[0]) if f.kind == 'structures')
        balls = [tuple(map(float, m)) for m in re.findall(r'<circle cx="([-\d.]+)" cy="([-\d.]+)" r="([\d.]+)"', picture)]
        labels = re.findall(r'<text x="([-\d.]+)" y="([-\d.]+)" font-size="6.5" text-anchor="(\w+)">([\d.]+)<', picture)
        self.assertEqual(len(labels), 2)
        for x, y, anchor, text in labels:
            half = qp.text_width(text, 6.5) / 2
            x, y = float(x) + {'start': half, 'middle': 0, 'end': -half}[anchor], float(y) - 2.3
            self.assertGreater(min(math.hypot(max(abs(x - a) - half, 0), max(abs(y - b) - 2.4, 0)) - r for a, b, r in balls), 0, text)

    def test_conformers(self):
        p, got = self.load('butane')
        self.assertEqual([x[1] for x in got], [0., .6, .6])
        self.assertAlmostEqual(sum(s.share for s in p.sets[0].states), 1.)

    def test_tables(self):
        p = qp.load(os.path.join(HERE, '..', 'examples', 'tables'))
        self.assertEqual([(t.kind, t.name, len(t.ys), t.checks) for t in p.tables], [('line', 'PMF against CV', 2, []), ('map', 'PMF over d(C–H) and d(O–H)', 1, []), ('bars', 'kcat and Km by variant', 2, [])])
        self.assertEqual((len(p.tables[1].basins), p.sets, p.left, p.idle), (2, [], [], []))
        for t in p.tables:
            with open(t.sheets[0].path, encoding='utf-8') as f:
                self.assertIn('Made-up numbers', f.readline())

    def test_numbers(self):
        p, got = self.load('numbers.json')
        self.assertEqual(got, [('R', 0.), ('TS1', 17.4), ('IM', 5.2), ('TS2', 12.8), ('P', -6.1)])


class Terminal(io.StringIO):
    def isatty(self):
        return True


class CommandLine(Reaction):
    def call(self, *args, err=None):
        out, err = io.StringIO(), err or io.StringIO()
        with contextlib.redirect_stdout(out), contextlib.redirect_stderr(err):
            code = qp.main(list(args))
        return code, out.getvalue(), err.getvalue()

    def test_folder(self):
        code, out, err = self.call(self.reaction(), '-o', self.at('out'), '--formats', 'docx,csv', '--unit', 'kJ/mol')
        self.assertEqual((code, err), (0, ''))
        for word in ('TS', '78.76', 'kJ/mol', 'R/broken.log', 'stops before the end', 'paper.docx'):
            self.assertIn(word, out)
        self.assertEqual(sorted(os.listdir(self.at('out'))), ['numbers.csv', 'paper.docx', 'paper.json'])

    def test_progress_is_shown_in_a_terminal(self):
        _, out, err = self.call(self.reaction(), '-o', self.at('out'), '--formats', 'csv', err=Terminal())
        self.assertIn('Reading 7 of 7 files', err)
        self.assertEqual(err.split('\r')[-1], '')                # wiped before the results are printed
        self.assertNotIn('Reading', out)

    def test_json_from_a_pipe(self):
        old, sys.stdin = sys.stdin, io.TextIOWrapper(io.BytesIO(b'{"states": [{"label": "R", "G": 0}, {"label": "TS", "G": 20.5}, {"label": "P", "G": -4}]}'))
        self.addCleanup(setattr, sys, 'stdin', old)
        code, out, _ = self.call('-', '-o', self.at('out'), '--formats', 'csv')
        self.assertEqual(code, 0)
        self.assertIn('20.5', out)

    def test_several_files(self):
        a, b = (gau(self.at(n + '.log'), E, atoms=chain(t)) for n, E, t in (('a', -158., 180), ('b', -157.999, 60)))
        code, out, _ = self.call(a, b, '-o', self.at('out'), '--formats', 'csv')
        self.assertEqual(code, 0)
        self.assertIn('0.63', out)

    def test_mistakes_get_one_plain_line(self):
        code, out, err = self.call(self.at('nowhere'))
        self.assertEqual((code, out), (2, ''))
        self.assertIn('nowhere', err)
        self.assertNotIn('Traceback', err)
        with open(self.at('file'), 'w'):
            pass
        code, _, err = self.call(self.reaction(), '-o', self.at('file', 'out'), '--formats', 'csv')
        self.assertEqual((code, len(err.strip().split('\n'))), (2, 1))
        self.assertIn(self.at('file', 'out'), err)

    def test_wide_letters_keep_the_columns(self):
        lines = qp.report(qp.load({'energy': 'G', 'states': {'반응물': 0, 'TS': 20, '전이 상태': 30.5, 'P': -4}})).split('\n')[1:5]
        columns = [sum(2 if unicodedata.east_asian_width(c) in 'WF' else 1 for c in x) for x in lines]
        self.assertEqual(len(set(columns)), 1, lines)


class Interface(Reaction, WithTables):
    """The server behind the browser interface."""

    def setUp(self):
        super().setUp()
        self.server = qp.Server(0)
        thread = threading.Thread(target=self.server.serve_forever, kwargs={'poll_interval': .02})
        thread.start()
        self.addCleanup(thread.join)
        self.addCleanup(self.server.close)

    def ask(self, path, data=None, host=None, token=None, raw=False):
        """(status, answer) of a request."""
        url = 'http://127.0.0.1:%d%s' % (self.server.server_address[1], path)
        head = {'X-Token': self.server.token if token is None else token, 'X-Tab': 'one'}
        if host:
            head['Host'] = host
        body = data if data is None or isinstance(data, bytes) else json.dumps(data).encode()
        try:
            with urllib.request.urlopen(urllib.request.Request(url, body, head)) as r:
                got, self.head = r.read(), r.headers
                return r.status, got if raw else json.loads(got)
        except urllib.error.HTTPError as e:
            with e:
                got = e.read()
                return e.code, got if raw else json.loads(got)

    def test_only_the_right_browser_gets_in(self):
        self.assertEqual(self.ask('/?t=' + self.server.token, raw=True)[0], 200)
        for path, k in (('/', {}), ('/?t=wrong', {}), ('/?t=' + self.server.token, {'host': 'evil.example'})):
            self.assertEqual(self.ask(path, raw=True, **k)[0], 403, (path, k))
        self.assertEqual(self.ask('/api/folder', {'path': self.dir}, token='wrong', raw=True)[0], 403)
        self.assertEqual(self.ask('/api/folder', {'path': self.dir}, host='evil.example', raw=True)[0], 403)
        self.assertEqual(self.server.server_address[0], '127.0.0.1')

    def test_the_address_that_opens_by_itself_works_once(self):
        """Everybody on a computer can see the command that started a browser, for as long as it runs."""
        address = self.server.invitation()
        path = address[address.index('/', 8):]
        self.assertNotIn(self.server.token, address)
        for bad in ('/?once=wrong', '/?once=', path + 'x'):
            self.assertEqual(self.ask(bad, raw=True)[0], 403, bad)
        self.assertEqual(self.ask(path, host='evil.example', raw=True)[0], 403)
        with urllib.request.urlopen(address) as r:              # the first visit goes on to the real one
            self.assertEqual((r.status, r.url), (200, self.server.address))
        self.assertEqual(self.ask(path, raw=True)[0], 403)
        self.assertEqual(self.ask('/?once=' + self.server.token, raw=True)[0], 403)

    def test_a_page_of_an_earlier_start(self):
        for action in ('folder', 'upload'):
            self.assertEqual(self.ask('/api/' + action, {}, token='of yesterday'), (403, {'error': 'This page belongs to an earlier start of qm2paper. Open the address it printed in the terminal.'}))

    def shown(self, answer):
        self.assertEqual(answer[0], 200, answer[1])
        return [[(x['label'], x['value']) for x in g['states']] for g in answer[1]['sets']], [(x['file'], x['why']) for x in answer[1]['left']]

    def test_what_lacks_an_energy_is_there_for_the_next_choice(self):
        got = first = self.ask('/api/paper', {'spec': {'folder': self.lacking()}})
        without = [[('R', '0.0'), ('TS1', '18.8'), ('TS2', '12.6'), ('P', '−6.3')]], [('IM.log', 'no Gibbs energy (no frequency job)')]
        self.assertEqual(self.shown(got), without)
        for energy, seen in (('G', without), ('E', ([[('R', '0.0'), ('TS1', '18.8'), ('IM', '6.3'), ('TS2', '12.6'), ('P', '−6.3')]], [])), ('H', (without[0], [('IM.log', 'no enthalpy (no frequency job)')])), ('G', without)):
            spec = got[1]['spec']
            self.assertEqual([x['label'] for x in spec['sets'][0]['states']], ['R', 'TS1', 'IM', 'TS2', 'P'])
            spec['sets'][0]['energy'] = energy
            got = self.ask('/api/paper', {'spec': spec})
            self.assertEqual(self.shown(got), seen, energy)
        self.assertEqual(got[1]['spec'], first[1]['spec'])
        body = json.loads(self.ask('/api/export', {'kind': 'json'}, raw=True)[1])                       # what is taken home holds what is in the paper
        self.assertEqual(([x['label'] for x in body['sets'][0]['states']], body['left_out']), (['R', 'TS1', 'TS2', 'P'], {'IM.log': 'no Gibbs energy (no frequency job)'}))
        body['sets'][0]['energy'] = 'E'
        q = qp.load(body)
        self.assertEqual([(os.path.basename(l.file), l.why) for l in q.left], [('IM.log', 'not in the list of states')])                      # that it has no Gibbs energy is no reason now

    def test_energies_that_can_be_chosen(self):
        """Those that the states which are shown or two of them all have: the others are left out for as long as it is shown."""
        got = self.ask('/api/paper', {'spec': {'folder': self.lacking()}})[1]
        for energy in ('G', 'E', 'H'):
            got['spec']['sets'][0]['energy'] = energy
            got = self.ask('/api/paper', {'spec': got['spec']})[1]
            self.assertEqual(got['sets'][0]['energies'], ['E', 'E0', 'H', 'G'], energy)
        typed = lambda *states, **k: self.ask('/api/paper', {'spec': dict({'states': [dict({'label': name}, **x) for name, x in states]}, **k)})[1]['sets'][0]['energies']
        self.assertEqual(typed(('R', {'E': 0, 'G': 0}), ('TS', {'E': 20, 'G': 19}), ('P', {'G': -5}), energy='G'), ['G'])       # a number that nobody gave cannot be asked for
        self.assertEqual(typed(('R', {'E': 0, 'G': 0}), ('P', {'E': 2, 'G': -5}), energy='G'), ['E', 'G'])
        for name in ('R', 'TS1'):
            os.remove(self.at(name + '.log'))
        got = self.ask('/api/paper', {'spec': {'folder': self.dir}})[1]
        for energy, names in (('G', ['TS2', 'P']), ('E', ['IM', 'TS2', 'P'])):
            got['spec']['sets'][0]['energy'] = energy
            got = self.ask('/api/paper', {'spec': got['spec']})[1]
            self.assertEqual((got['sets'][0]['energies'], [x['label'] for x in got['sets'][0]['states']]), (['E', 'E0', 'H', 'G'], names))
        os.remove(self.at('TS2.log'))
        got = self.ask('/api/paper', {'spec': {'folder': self.dir, 'energy': 'E'}})[1]                 # one of two has it: nothing to compare
        self.assertEqual((got['sets'][0]['energies'], len(got['sets'][0]['states'])), (['E'], 2))

    def test_choices_of_the_one_state_that_is_left(self):
        """Three structures at three levels: one of them is shown, with what it has, and the others for the energy that all have."""
        gau(self.at('one.log'), -158., '# opt freq b3lyp/6-31g(d)', chain(180), ZPE=.13, dH=.14, dG=.1, freqs=(50., 900.))
        gau(self.at('two.log'), -157., '# opt pbe1pbe/6-31g(d)', chain(60))
        gau(self.at('three.log'), -156., '# opt hf/6-31g(d)', chain(100))
        first = got = self.ask('/api/paper', {'spec': {'folder': self.dir}})[1]
        seen = lambda a: [(x['energy'], x['level'], x['energies'], x['levels'], [y['label'] for y in x['states']]) for x in a['sets']]
        self.assertEqual(seen(got), [('G', 'B3LYP/6-31G(d)', ['E', 'E0', 'H', 'G'], ['B3LYP/6-31G(d)'], ['one'])])
        self.assertEqual(seen(self.ask('/api/paper', {'spec': got['spec']})[1]), seen(first))
        got['spec']['sets'][0]['energy'] = 'E'
        got = self.ask('/api/paper', {'spec': got['spec']})[1]
        self.assertEqual(got['sets'][0]['levels'], ['B3LYP/6-31G(d)', 'HF/6-31G(d)', 'PBE0/6-31G(d)'])
        for level, name in (('HF/6-31G(d)', 'three'), ('PBE0/6-31G(d)', 'two'), ('B3LYP/6-31G(d)', 'one')):
            got['spec']['sets'][0]['level'] = level
            got = self.ask('/api/paper', {'spec': got['spec']})[1]
            self.assertEqual([y['label'] for y in got['sets'][0]['states']], [name])

    def test_a_level_that_only_some_structures_have(self):
        for name, E, turn, method in (('a', -158., 180, 'b3lyp'), ('b', -158.01, 60, 'b3lyp'), ('c', -158.02, 100, 'b3lyp'), ('d', -157.9, 140, 'm062x'), ('e', -157.91, 80, 'm062x')):
            gau(self.at(name + '.log'), E, '# opt freq %s/6-31g(d)' % method, chain(turn), ZPE=.13, dH=.14, dG=.1, freqs=(50., 900.))
        got = first = self.ask('/api/paper', {'spec': {'folder': self.dir}})
        self.assertEqual(self.shown(first), ([[('c', '0.0'), ('b', '6.3'), ('a', '12.6')]], [('d.log', 'no energy at B3LYP/6-31G(d)'), ('e.log', 'no energy at B3LYP/6-31G(d)')]))
        for level, seen in (('M06-2X/6-31G(d)', ([[('e', '0.00'), ('d', '6.28')]], [(x + '.log', 'no energy at M06-2X/6-31G(d)') for x in 'abc'])), ('B3LYP/6-31G(d)', self.shown(first))):
            self.assertEqual(got[1]['sets'][0]['levels'], ['B3LYP/6-31G(d)', 'M06-2X/6-31G(d)'])
            got[1]['spec']['sets'][0]['level'] = level
            got = self.ask('/api/paper', {'spec': got[1]['spec']})
            self.assertEqual((self.shown(got), got[1]['sets'][0]['level'], got[1]['sets'][0]['energy']), (seen, level, 'G'))

    def test_a_change_of_words_changes_no_number(self):
        """All count when the level is chosen at first, and those with frequencies once Gibbs energies are asked for."""
        for name, E, turn, method, freq in (('a', -156., 180, 'hf', 0), ('b', -156.01, 60, 'hf', 0), ('c', -156.02, 100, 'hf', 1), ('d', -156.03, 140, 'hf', 1), ('e', -157.91, 80, 'b3lyp', 0), ('f', -157.92, 160, 'b3lyp', 0)):
            gau(self.at(name + '.log'), E, '# opt%s %s/6-31g(d)' % (' freq' * freq, method), chain(turn), **(dict(ZPE=.13, dH=.14, dG=.1, freqs=(50., 900.)) if freq else {}))
            if freq:
                gau(self.at(name + '_sp.log'), E - 2 + .02 * (name == 'd'), '# m062x/def2tzvp', chain(turn))
        first = got = self.ask('/api/paper', {'spec': {'folder': self.dir}})
        for title in ('One', 'Two'):
            got[1]['spec']['title'] = title
            got = self.ask('/api/paper', {'spec': got[1]['spec']})
            self.assertEqual((self.shown(got)[0], got[1]['sets'][0]['level'], got[1]['sets'][0]['energy']), (self.shown(first)[0], first[1]['sets'][0]['level'], first[1]['sets'][0]['energy']))

    def test_conformers_stay_sorted(self):
        for name, turn, E, dG in (('a', 180, -158., .1), ('b', 60, -158.002, .105), ('c', 100, -157.999, .095)):
            gau(self.at(name + '.log'), E, '# opt freq b3lyp/6-31g(d)', chain(turn), ZPE=.13, dH=.14, dG=dG, freqs=(50., 900.))
        first = got = self.ask('/api/paper', {'spec': {'folder': self.dir}})
        names = lambda: [x for x, _ in self.shown(got)[0][0]]
        for key, v, order in (('energy', 'G', 'cab'), ('energy', 'E', 'bac'), ('type', 'reaction', 'cab'), ('type', 'conformers', 'bac'), ('energy', 'G', 'cab')):       # by the energy that is shown
            got[1]['spec']['sets'][0][key] = v
            got[1]['spec']['sets'][0].pop('reference', None)
            got = self.ask('/api/paper', {'spec': got[1]['spec']})
            self.assertEqual(''.join(names()), order, (key, v))
        self.assertEqual((got[1]['spec'], got[1]['sets']), (first[1]['spec'], first[1]['sets']))
        self.assertNotIn('//', self.ask('/api/export', {'kind': 'json'}, raw=True)[1].decode())
        g = got[1]['spec']['sets'][0]
        g['states'].reverse()                                                   # until somebody gives them another order
        del g[qp.ORDER]
        for energy in 'GEG':
            got[1]['spec']['sets'][0]['energy'] = energy
            got = self.ask('/api/paper', {'spec': got[1]['spec']})
            self.assertEqual(''.join(names()), 'bac')

    def test_a_doubt_about_the_order_stays(self):
        for name, E, turn, freqs in (('cis', -158., 180, (50., 900.)), ('barrier', -157.97, 120, (-600., 900.)), ('trans', -158.01, 60, (60., 900.))):
            gau(self.at(name + '.log'), E, '# opt%s freq b3lyp/6-31g(d)' % ('=(ts,calcfc)' if name == 'barrier' else ''), chain(turn), ZPE=.13, dH=.14, dG=.1, freqs=freqs)
        doubt = 'The names do not say which side is the reactant. cis was taken because it is higher in energy.'
        got = self.ask('/api/paper', {'spec': {'folder': self.dir}})[1]
        self.assertEqual(got['sets'][0]['checks'][0], doubt)
        got['spec']['title'] = 'Another'
        got = self.ask('/api/paper', {'spec': got['spec']})[1]
        self.assertEqual(got['sets'][0]['checks'][0], doubt)
        moved = json.loads(json.dumps(got['spec']))
        moved['sets'][0]['states'].reverse()
        del moved['sets'][0][qp.ORDER]
        self.assertNotIn('reactant', ' '.join(self.ask('/api/paper', {'spec': moved})[1]['sets'][0]['checks']))
        got['spec']['sets'][0]['states'][0]['label'] = 'Reactant'
        self.assertNotIn('reactant.', ' '.join(self.ask('/api/paper', {'spec': got['spec']})[1]['sets'][0]['checks']))

    def left_out(self, spec, *labels):
        """Leave states out as the window does it, and only these."""
        spec = json.loads(json.dumps(spec))
        for g in spec['sets']:
            for x in g['states']:
                x.pop('unused', None)
                if '%s/%s' % (g['name'], x['label']) in labels or x['label'] in labels:
                    x['unused'] = True
        return self.ask('/api/paper', {'spec': spec})

    def test_states_that_the_window_leaves_out(self):
        first = self.ask('/api/paper', {'spec': {'folder': self.reaction()}})[1]
        spec = json.loads(json.dumps(first['spec']))
        spec['sets'][0]['reference'] = 'P'
        got = self.left_out(spec, 'P')
        self.assertEqual(self.shown(got), ([[('R', '0.0'), ('TS', '18.8')]], [('R/broken.log', 'stops before the end of the calculation')]))    # it has a row of its own there
        spec = got[1]['spec']
        self.assertEqual([(x['label'], x.get('unused')) for x in spec['sets'][0]['states']], [('R', None), ('TS', None), ('P', True)])
        self.assertEqual(spec['sets'][0]['reference'], 'P')
        self.assertIn('P/opt.logleft out by hand', re.sub('<[^>]+>', '', got[1]['page']))
        body = self.ask('/api/export', {'kind': 'json'}, raw=True)[1].decode()                          # what is taken home knows nothing of the marks
        self.assertEqual((body.count('unused'), body.count('//'), json.loads(body)['left_out']['P/sp.log']), (0, body.count('SMD(water)/M06-2X/def2-TZVP//'), 'left out by hand'))
        self.assertEqual([x['label'] for x in json.loads(body)['sets'][0]['states']], ['R', 'TS'])
        got = self.left_out(spec, 'R', 'P')
        self.assertEqual(self.shown(got)[0], [[('TS', '0.0')]])
        got = self.left_out(got[1]['spec'])
        self.assertEqual(self.shown(got)[0], [[('R', '6.3'), ('TS', '25.1'), ('P', '0.0')]])
        del got[1]['spec']['sets'][0]['reference']
        got = self.ask('/api/paper', {'spec': got[1]['spec']})
        self.assertEqual((got[1]['spec'], got[1]['sets'], got[1]['left']), (first['spec'], first['sets'], first['left']))

    def test_whole_sets_that_the_window_leaves_out(self):
        for folder in ('air', 'mid', 'water'):
            for name, E, turn in (('R', -158., 180), ('P', -158.01, 60)):
                gau(self.at(folder, name + '.log'), E, '# opt b3lyp/6-31g(d)', chain(turn))
        first = got = self.ask('/api/paper', {'spec': {'folder': self.dir}})
        self.assertEqual([g['at'] for g in got[1]['sets']], [0, 1, 2])
        for out, at in ((['air/R', 'air/P'], [1, 2]), (['R', 'air/P', 'mid/P'], [2]), (['mid/R', 'mid/P'], [0, 2]), ([], [0, 1, 2])):
            got = self.left_out(got[1]['spec'], *out)
            self.assertEqual(got[0], 200, got[1])
            self.assertEqual([g['at'] for g in got[1]['sets']], at)
            self.assertEqual([g['name'] for g in got[1]['spec']['sets']], ['air', 'mid', 'water'])
            self.assertEqual([g['name'] for g in got[1]['sets']], [('air', 'mid', 'water')[k] for k in at])
        self.assertEqual(got[1]['spec'], first[1]['spec'])
        self.assertEqual(self.left_out(got[1]['spec'], 'R', 'P')[0], 400)

    def test_the_places_of_what_the_window_leaves_out(self):
        """Molecules of a sum stand before the first sum that needs them, wherever that is."""
        states = [{'label': 'A', 'E': -1}, {'label': 'B', 'E': -2}, {'label': 'A + B', 'sum': ['A', 'B']}, {'label': 'TS', 'E': -2.97}, {'label': 'C', 'E': -2.01}, {'label': 'A + C', 'sum': ['A', 'C']}]
        got = first = self.ask('/api/paper', {'spec': {'energy': 'E', 'numbers_in': 'hartree', 'states': states}})
        for out, rows in ((['B', 'A + B'], ['TS', 'A + C']), (['A', 'B', 'A + B', 'C', 'A + C'], ['TS']), (['C', 'A + C'], ['A + B', 'TS']), ([], ['A + B', 'TS', 'A + C'])):
            got = self.left_out(got[1]['spec'], *out)
            self.assertEqual([x for x, _ in self.shown(got)[0][0]], rows)
            self.assertEqual([x['label'] for x in got[1]['spec']['sets'][0]['states']], ['A', 'B', 'A + B', 'TS', 'C', 'A + C'])
        self.assertEqual(got[1]['spec'], first[1]['spec'])

    def test_what_lacks_a_level_is_there_for_the_next_choice(self):
        folder = self.lacking()
        for name, E in (('R', -158.3), ('TS1', -158.25), ('TS2', -158.27), ('P', -158.31)):
            gau(self.at(name + '_sp.log'), E, '# m062x/def2tzvp', chain(dict(R=180, TS1=120, TS2=90, P=60)[name]))
        got = first = self.ask('/api/paper', {'spec': {'folder': folder, 'energy': 'E'}})
        self.assertEqual([x for x, _ in self.shown(got)[0][0]], ['R', 'TS1', 'IM', 'TS2', 'P'])
        for level, names, left in (('M06-2X/def2-TZVP', ['R', 'TS1', 'TS2', 'P'], [('IM.log', 'no energy at M06-2X/def2-TZVP')]), ('B3LYP/6-31G(d)', ['R', 'TS1', 'IM', 'TS2', 'P'], self.shown(first)[1])):
            got[1]['spec']['sets'][0]['level'] = level
            got = self.ask('/api/paper', {'spec': got[1]['spec']})
            self.assertEqual([x for x, _ in self.shown(got)[0][0]], names)
            self.assertEqual(self.shown(got)[1], left)
        self.assertEqual(self.shown(got), self.shown(first))

    def test_folder_to_paper(self):
        status, got = self.ask('/api/paper', {'spec': {'folder': self.reaction()}})
        self.assertEqual(status, 200)
        rows = got['sets'][0]['states']
        self.assertEqual([(r['label'], r['value']) for r in rows], [('R', '0.0'), ('TS', '18.8'), ('P', '−6.3')])
        self.assertEqual([x['why'] for x in got['left']], ['stops before the end of the calculation'])
        self.assertIn('18.8 kcal/mol', text_of(got['page']))

    def test_changes_made_in_the_browser(self):
        spec = self.ask('/api/paper', {'spec': {'folder': self.reaction()}})[1]['spec']
        spec['title'], spec['sets'][0]['unit'] = 'A new title', 'kJ/mol'
        spec['sets'][0]['states'][0]['label'] = spec['sets'][0]['reference'] = 'Reactant'
        del spec['sets'][0]['states'][2]
        got = self.ask('/api/paper', {'spec': spec})[1]
        self.assertEqual([(r['label'], r['value']) for r in got['sets'][0]['states']], [('Reactant', '0.0'), ('TS', '78.8')])
        page = got['page']
        self.assertIn('A new title', page)
        self.assertIn('Reactant', page)

    def test_level_can_be_changed_and_changed_back(self):
        got = self.ask('/api/paper', {'spec': {'folder': self.reaction()}})[1]
        first = got['sets'][0]['level']
        self.assertEqual(sorted(got['sets'][0]['levels']), ['B3LYP-D3(BJ)/6-31G(d)', 'SMD(water)/M06-2X/def2-TZVP'])
        for level in ('B3LYP-D3(BJ)/6-31G(d)', 'SMD(water)/M06-2X/def2-TZVP'):
            got['spec']['sets'][0]['level'] = level
            got = self.ask('/api/paper', {'spec': got['spec']})[1]
            self.assertTrue(got['sets'][0]['level'].startswith(level))
        self.assertEqual(got['sets'][0]['level'], first)

    def test_mistakes_come_back_as_words(self):
        status, got = self.ask('/api/paper', {'spec': {'folder': self.at('nowhere')}})
        self.assertEqual(status, 400)
        self.assertIn('nowhere', got['error'])

    def test_looking_through_folders(self):
        self.reaction()
        got = self.ask('/api/folder', {'path': self.dir})[1]
        self.assertEqual([(f['name'], f['outputs']) for f in got['folders']], [('P', 2), ('R', 3), ('TS', 2)])
        self.assertEqual((got['parent'], got['tables']), (os.path.dirname(self.dir), []))
        self.assertEqual(self.ask('/api/folder', {'path': self.at('nowhere')})[0], 400)
        for name in ('b.csv', 'a.tsv', 'P/c.csv', 'c.txt'):
            self.put(name, self.PMF)
        got = self.ask('/api/folder', {'path': self.dir})[1]
        self.assertEqual((got['tables'], [f['outputs'] for f in got['folders']]), ([{'name': x, 'path': self.at(x)} for x in ('a.tsv', 'b.csv')], [3, 3, 2]))

    def upload(self, name, path):
        with open(path, 'rb') as f:
            return self.ask('/api/upload?name=' + urllib.parse.quote(name), f.read())

    def test_links_that_lead_nowhere(self):
        folder = self.reaction()
        before = self.ask('/api/folder', {'path': folder})
        try:
            for name in ('0', '0.log', '0.json', 'R/0', 'R/0.log'):         # each points to itself
                os.symlink(os.path.basename(name), os.path.join(folder, name))
        except OSError:
            self.skipTest('no links here')
        self.assertEqual(self.ask('/api/folder', {'path': folder}), before)

    def test_pasted_paths(self):
        """Windows copies a path in quotes, the Mac one with spaces too; the path of a file means its folder."""
        folder, odd = os.path.dirname(gau(self.at('my data', 'R.log'), -76.4)), self.at("it's")
        os.makedirs(odd)
        for given in ('"%s"' % folder, "'%s'" % folder, ' %s\n' % folder, folder + os.sep, os.path.join(folder, 'R.log'), '"%s"' % os.path.join(folder, 'R.log')):
            self.assertEqual(self.ask('/api/folder', {'path': given})[1].get('path'), folder, given)
        self.assertEqual(self.ask('/api/folder', {'path': odd})[1]['path'], odd)
        status, got = self.ask('/api/folder', {'path': '"%s"' % self.at('none')})
        self.assertEqual((status, got['error']), (400, 'Folder not found: ' + self.at('none')))

    def test_the_other_drives_of_windows_are_above_the_top_folder(self):
        top = os.path.abspath(os.sep)
        with unittest.mock.patch.object(os, 'listdrives', lambda: ['C:\\', 'D:\\', 'E:\\'], create=True):
            for place, want in ((top, [d for d in ('C:\\', 'D:\\', 'E:\\') if d != top]), (self.dir, [])):
                self.assertEqual([f['path'] for f in qp.look(place)['folders'] if re.match(r'[A-Z]:.$', f['path'])], want)

    def test_files_from_another_computer(self):
        self.reaction()
        for name in ('R', 'TS', 'P'):
            for x in ('opt.log', 'sp.log'):
                self.assertEqual(self.upload('my reaction/%s/%s' % (name, x), self.at(name, x))[0], 200)
        got = self.ask('/api/paper', {'spec': {'uploaded': True}})[1]
        self.assertEqual([r['label'] for r in got['sets'][0]['states']], ['R', 'TS', 'P'])
        self.assertEqual((got['name'], got['place']), ('my reaction', ''))
        got = self.ask('/api/paper', {'spec': got['spec'], 'options': {}})[1]              # after a reload of the page
        self.assertEqual((got['name'], got['place']), ('my reaction', ''))
        status, data = self.ask('/api/export', {'kind': 'zip'}, raw=True)
        self.assertEqual(status, 200)
        with zipfile.ZipFile(io.BytesIO(data)) as z:
            names = {n.split('/', 1)[1] for n in z.namelist()}
            spec = json.loads(z.read(next(n for n in z.namelist() if n.endswith('paper.json'))))
        self.assertLessEqual({'paper.docx', 'paper.html', 'paper.json', 'numbers.csv', 'structures.xyz', 'figures/Figure_1.svg'}, names)
        self.assertEqual(spec['folder'], 'my reaction')

    def test_files_that_come_at_the_same_time(self):
        """The browser sends four at once, while the folders for them are only being made."""
        path, wrong = gau(self.at('a.log'), -76.4), []

        def send(first):
            for n in range(first, 60, 4):
                status, got = self.upload('all/%d/%d/%d.log' % (n // 8, n // 4, n), path)
                if status != 200:
                    wrong.append(got)
        four = [threading.Thread(target=send, args=(k,)) for k in range(4)]
        for t in four:
            t.start()
        for t in four:
            t.join()
        self.assertEqual(wrong, [])

    def test_files_with_names_that_say_nothing(self):
        """They come without a folder, so the structure is named after its formula."""
        gau(self.at('opt.log'), -158., '# opt freq b3lyp/6-31g(d)', chain(180), ZPE=.13, dH=.14, dG=.1, freqs=(50., 900.))
        gau(self.at('sp.log'), -158.3, '# m062x/def2tzvp', chain(180), nbf=99)
        for files in (('opt.log',), ('opt.log', 'sp.log')):
            batch = 'batch%d' % len(files)
            for name in files:
                with open(self.at(name), 'rb') as f:
                    self.ask('/api/upload?batch=%s&name=%s' % (batch, name), f.read())
            got = self.ask('/api/paper', {'spec': {'uploaded': batch}})[1]
            self.assertEqual([r['label'] for r in got['sets'][0]['states']], ['C4H2'])
            self.assertEqual((got['name'], got['place']), ('outputs', ''))
            self.assertNotIn(batch, got['page'])

    PMF = 'CV (Å),PMF (kcal/mol),err\n1,0.0,0.1\n2,18.0,0.3\n3,-2.0,0.2\n'
    KIN = 'Variant,kcat (s-1),kcat err,Km (mM)\nWT,12.3,0.4,4.1\nK45A,0.4,0.1,8.8\n'

    def test_tables_in_the_window(self):
        self.put('pmf.csv', self.PMF)
        self.put('kin.csv', self.KIN)
        first = got = self.ask('/api/paper', {'spec': {'folder': self.dir}})[1]
        kin, pmf = got['tables']
        self.assertEqual(kin, {'at': 0, 'name': 'kcat and Km by variant', 'kind': 'bars', 'several': False, 'x': 'Variant', 'xname': 'Variant', 'over': '', 'overname': '', 'map': [], 'axis': None, 'checks': [], 'curves': [
            {'label': 'kcat (s⁻¹)', 'ref': 'kcat (s-1)', 'error': 'kcat err', 'files': ['kin.csv']}, {'label': 'Km (mM)', 'ref': 'Km (mM)', 'error': '', 'files': ['kin.csv']}], 'columns': [
                {'ref': 'Variant', 'title': 'Variant', 'numbers': False, 'error': ''}, {'ref': 'kcat (s-1)', 'title': 'kcat (s⁻¹)', 'numbers': True, 'error': 'kcat err'},
                {'ref': 'kcat err', 'title': 'kcat err', 'numbers': True, 'error': ''}, {'ref': 'Km (mM)', 'title': 'Km (mM)', 'numbers': True, 'error': ''}]})
        self.assertEqual((pmf['at'], pmf['kind'], pmf['x'], pmf['xname'], [c['label'] for c in pmf['curves']]), (1, 'line', 'CV (Å)', 'CV (Å)', ['PMF (kcal/mol)']))
        self.assertEqual((got['sets'], got['left'], got['idle'], got['spec']['sets']), ([], [], [], []))
        t = got['spec']['tables'][1]                            # what the window does to it
        t.update(name='The barrier', x={'ξ (Å)': 'CV (Å)'}, y=[{'Free energy (kcal/mol)': 'PMF (kcal/mol)'}], error=[''])
        got['spec']['tables'].reverse()
        got = self.ask('/api/paper', {'spec': got['spec']})[1]
        self.assertEqual([(t['name'], t['x'], t['xname'], [(c['label'], c['ref'], c['error']) for c in t['curves']]) for t in got['tables'][:1]],
                         [('The barrier', 'CV (Å)', 'ξ (Å)', [('Free energy (kcal/mol)', 'PMF (kcal/mol)', '')])])
        words = text_of(got['page'])
        self.assertIn('Figure 1 shows free energy against ξ', words)
        self.assertNotEqual(got['spec'], first['spec'])
        del got['spec']['tables'][0]['plot']                    # another column may ask for another kind of figure
        got['spec']['tables'][0].update(x=3, y=['PMF (kcal/mol)'])
        self.assertEqual(self.ask('/api/paper', {'spec': got['spec']})[1]['tables'][0]['kind'], 'points')

    def test_a_map_in_the_window(self):
        self.put('fes.csv', Maps.surface(self, Maps.WELLS, Maps.X, Maps.Y))
        got = self.ask('/api/paper', {'spec': {'folder': self.dir}})[1]
        see = lambda got: [got['tables'][0][k] for k in ('name', 'kind', 'x', 'xname', 'over', 'overname', 'map', 'axis')]
        one, two = 'CV1 (Å)', 'CV2 (Å)'
        self.assertEqual(see(got), ['PMF over CV1 and CV2', 'map', one, one, two, two, [one, two], None])
        self.assertEqual(got['spec']['tables'][0]['x'], [one, two])
        got['spec']['tables'][0]['x'] = [two, {'ψ (Å)': one}]                  # the axes change places, and one gets another name
        got = self.ask('/api/paper', {'spec': got['spec']})[1]
        self.assertEqual(see(got), ['PMF over CV2 and ψ', 'map', two, two, one, 'ψ (Å)', [two, one], None])
        got['spec']['tables'][0].update(plot='points', x=two)
        got = self.ask('/api/paper', {'spec': got['spec']})[1]
        self.assertEqual(see(got), ['PMF against CV2', 'points', two, two, '', '', [one, two], 'PMF'][:7] + [None])

    def test_a_name_that_was_found_follows_the_figure(self):
        self.put('kin.csv', self.KIN)
        got = self.ask('/api/paper', {'spec': {'folder': self.dir}})[1]
        t = got['spec']['tables'][0]
        del t['plot']
        t.update(x='Km (mM)', y=['kcat (s-1)'], error=['kcat err'])
        got = self.ask('/api/paper', {'spec': got['spec']})[1]
        self.assertEqual((got['tables'][0]['name'], got['tables'][0]['kind']), ('kcat against Km', 'line'))
        got['spec']['tables'][0]['name'] = 'Mine'
        for x in ('Variant', 'Km (mM)'):
            got['spec']['tables'][0].update(x=x, plot='bars')
            got = self.ask('/api/paper', {'spec': got['spec']})[1]
            self.assertEqual(got['tables'][0]['name'], 'Mine')
        self.assertNotIn('//', json.dumps(json.loads(qp.as_input(qp.load(self.dir), self.dir))['tables']))

    def test_curves_of_several_files_in_the_window(self):
        for name in ('2', '10'):                                # a page would sort these names, so they come as a list
            self.put('pmf_%s.csv' % name, self.PMF)
        got = self.ask('/api/paper', {'spec': {'folder': self.dir}})[1]
        t = got['tables'][0]
        self.assertEqual((t['several'], t['axis'], [(c['label'], c['files']) for c in t['curves']]), (True, 'PMF', [('2', ['pmf_2.csv']), ('10', ['pmf_10.csv'])]))
        self.assertEqual(got['spec']['tables'][0]['file'], [{'2': 'pmf_2.csv'}, {'10': 'pmf_10.csv'}])
        got['spec']['tables'][0]['file'] = [{'WT': 'pmf_10.csv'}]
        got = self.ask('/api/paper', {'spec': got['spec']})[1]
        self.assertEqual(([c['label'] for c in got['tables'][0]['curves']], got['idle']), (['PMF (kcal/mol)'], ['pmf_2.csv']))

    def test_tables_that_the_window_leaves_out(self):
        rest = lambda x: {k: v for k, v in x.items() if k not in ('made by', 'left_out', 'title', qp.TITLE)}
        self.put('pmf.csv', self.PMF)
        self.put('kin.csv', self.KIN)
        self.put('e.csv', TablesOfStates.PATH)
        first = self.ask('/api/paper', {'spec': {'folder': self.dir}})[1]
        spec = json.loads(json.dumps(first['spec']))
        spec['tables'][0]['unused'] = True
        got = self.ask('/api/paper', {'spec': spec})[1]
        self.assertEqual(([(t['at'], t['name']) for t in got['tables']], [g['at'] for g in got['sets']], got['idle']), ([(1, 'PMF against CV')], [0], []))
        self.assertEqual(rest(got['spec']), rest(spec))
        self.assertNotIn('kin.csv', got['page'])
        body = self.ask('/api/export', {'kind': 'json'}, raw=True)[1].decode()
        self.assertEqual((body.count('unused'), body.count('//'), [t['name'] for t in json.loads(body)['tables']]), (0, 0, ['PMF against CV']))
        for x in [spec['tables'][1]] + spec['sets'][0]['states'][1:]:
            x['unused'] = True
        got = self.ask('/api/paper', {'spec': spec})[1]
        self.assertEqual((got['tables'], [len(g['states']) for g in got['sets']], rest(got['spec']), got['left'], got['idle']), ([], [1], rest(spec), [], []))
        self.assertEqual(re.findall('e.csv#[0-9]left out by hand', re.sub('<[^>]+>', '', got['page'])), ['e.csv#%dleft out by hand' % k for k in range(3, 3 + len(spec['sets'][0]['states'][1:]))])
        spec['sets'][0]['states'][0]['unused'] = True
        self.assertEqual(self.ask('/api/paper', {'spec': spec}), (400, {'error': 'Everything was left out.', 'print': False}))
        for x in spec['tables'] + spec['sets'][0]['states'][:2]:
            x.pop('unused')
        got = self.ask('/api/paper', {'spec': spec})[1]
        self.assertEqual((len(got['tables']), [len(g['states']) for g in got['sets']], rest(got['spec'])), (2, [2], rest(spec)))
        for x in spec['sets'][0]['states'][2:]:
            x.pop('unused')
        self.assertEqual(self.ask('/api/paper', {'spec': spec})[1]['spec'], first['spec'])
        for x in spec['sets'][0]['states']:                     # a paper of tables alone
            x['unused'] = True
        got = self.ask('/api/paper', {'spec': spec})[1]
        self.assertEqual((len(got['tables']), got['sets'], rest(got['spec'])), (2, [], rest(spec)))

    def test_the_title_goes_with_the_contents_until_somebody_writes_one(self):
        self.put('pmf.csv', self.PMF)
        self.put('kin.csv', self.KIN)
        got = self.ask('/api/paper', {'spec': {'folder': self.dir}})[1]
        for unused, title in ((True, 'PMF against CV'), (False, 'kcat and Km by variant; PMF against CV'), (True, 'Mine'), (False, 'Mine')):
            if unused:
                got['spec']['tables'][0]['unused'] = True
            else:
                del got['spec']['tables'][0]['unused']
            if title == 'Mine' and unused:
                got['spec']['title'] = title
            got = self.ask('/api/paper', {'spec': got['spec']})[1]
            self.assertEqual((got['spec']['title'], '<h1>%s</h1>' % title in got['page']), (title, True))
        self.assertNotIn('//', self.ask('/api/export', {'kind': 'json'}, raw=True)[1].decode())

    def test_tables_that_wait_can_be_added(self):
        self.reaction()
        self.put('pmf.csv', self.PMF)
        self.put('e.csv', TablesOfStates.PATH)
        got = self.ask('/api/paper', {'spec': {'folder': self.dir}})[1]
        self.assertEqual((got['tables'], sorted(got['idle']), len(got['sets'])), ([], ['e.csv', 'pmf.csv'], 1))
        got['spec']['sets'][0]['states'][-1]['unused'] = True
        got = self.ask('/api/paper', {'spec': dict(got['spec'], files=['pmf.csv'])})[1]
        self.assertEqual(([(t['at'], t['name']) for t in got['tables']], got['idle'], [len(g['states']) for g in got['sets']]), ([(0, 'PMF against CV')], ['e.csv'], [2]))
        self.assertNotIn('files', got['spec'])
        got = self.ask('/api/paper', {'spec': dict(got['spec'], files=['e.csv'])})[1]
        self.assertEqual(([g['at'] for g in got['sets']], len(got['spec']['sets']), got['spec']['sets'][0]['states'][-1]['unused'], len(got['tables']), got['idle']), ([0, 1], 2, True, 1, []))

    def test_several_tables_in_one_file(self):
        self.put('pmf.txt', Tables.REPORT)
        got = self.ask('/api/paper', {'spec': {'folder': self.dir, 'files': ['pmf.txt']}})[1]
        self.assertEqual(([(t['name'], t['curves'][0]['files']) for t in got['tables']], got['idle']), ([('s1 PMF', ['pmf.txt']), ('s2 PMF', ['pmf.txt#20'])], ['pmf.txt#4', 'pmf.txt#16']))
        got['spec']['tables'][1]['unused'] = True
        got = self.ask('/api/paper', {'spec': dict(got['spec'], files=['pmf.txt#16'])})[1]
        self.assertEqual(([(t['at'], t['name']) for t in got['tables']], got['idle']), ([(0, 's1 PMF'), (2, 'target, <xi>, and C-H by s2 window')], ['pmf.txt#4']))
        del got['spec']['tables'][1]['unused']
        got = self.ask('/api/paper', {'spec': got['spec']})[1]
        self.assertEqual([t['name'] for t in got['tables']], ['s1 PMF', 's2 PMF', 'target, <xi>, and C-H by s2 window'])

    def test_tables_from_another_computer(self):
        def send(batch, *names):
            for name in names:
                with open(self.at(name), 'rb') as f:
                    self.assertEqual(self.ask('/api/upload?batch=%s&name=%s' % (batch, urllib.parse.quote(name)), f.read())[0], 200)

        self.put('pmf.csv', self.PMF)
        self.put('kin.csv', self.KIN)
        self.put('all/pmf.csv', self.PMF)
        self.put('book.xlsx', b'PK\x03\x04')
        gau(self.at('sp.log'), -158.3, '# m062x/def2tzvp', chain(180), nbf=99)
        send('a', 'pmf.csv')
        got = self.ask('/api/paper', {'spec': {'uploaded': 'a'}})[1]
        self.assertEqual((got['name'], got['place'], len(got['tables'])), ('pmf', '', 1))
        with zipfile.ZipFile(io.BytesIO(self.ask('/api/export', {'kind': 'zip'}, raw=True)[1])) as z:
            self.assertEqual({n.split('/')[0] for n in z.namelist()}, {'pmf_paper'})
            self.assertEqual(json.loads(z.read('pmf_paper/paper.json'))['folder'], '.')
        send('g', 'all/pmf.csv')
        self.assertEqual(self.ask('/api/paper', {'spec': {'uploaded': 'g'}})[1]['name'], 'all')
        send('b', 'pmf.csv', 'kin.csv')
        got = self.ask('/api/paper', {'spec': {'uploaded': 'b'}})[1]
        self.assertEqual((got['name'], len(got['tables'])), ('tables', 2))
        send('c', 'pmf.csv', 'sp.log')
        got = self.ask('/api/paper', {'spec': {'uploaded': 'c'}})[1]
        self.assertEqual((got['name'], len(got['tables']), got['idle']), ('outputs', 0, ['pmf.csv']))
        got = self.ask('/api/paper', {'spec': {'uploaded': 'c', 'files': ['pmf.csv']}})[1]             # chosen by name, not with a folder
        self.assertEqual((got['name'], len(got['tables']), got['idle']), ('outputs', 1, []))
        send('d', 'pmf.csv', 'book.xlsx')
        got = self.ask('/api/paper', {'spec': {'uploaded': 'd', 'files': ['pmf.csv', 'book.xlsx']}})[1]
        self.assertEqual((len(got['tables']), got['left']), (1, [{'file': 'book.xlsx', 'why': 'cannot be read as a workbook', 'line': 0}]))
        send('e', 'book.xlsx')
        self.assertEqual(self.ask('/api/paper', {'spec': {'uploaded': 'e', 'files': ['book.xlsx']}})[1]['error'], 'book.xlsx cannot be read as a workbook.')

    def test_the_place_of_uploads_is_not_shown(self):
        self.ask('/api/upload?batch=one&name=a.log', b' Entering Gaussian System, Link 0=g16\n')
        self.ask('/api/upload?batch=two&name=my%20reaction/a.log', b' Entering Gaussian System, Link 0=g16\n')
        for batch, name in (('one', 'outputs'), ('two', 'my reaction')):
            status, got = self.ask('/api/paper', {'spec': {'uploaded': batch}})
            self.assertEqual(status, 400)
            self.assertIn(name, got['error'])
            self.assertNotIn(os.path.basename(self.server.folder), got['error'])

    def test_a_wrong_input_changes_nothing(self):
        def saved():
            with zipfile.ZipFile(io.BytesIO(self.ask('/api/export', {'kind': 'zip'}, raw=True)[1])) as z:
                return z.namelist(), [json.loads(z.read(x)) for x in z.namelist() if x.endswith('paper.json')][0]['folder']
        self.ask('/api/paper', {'spec': {'folder': self.reaction()}})
        self.ask('/api/upload?batch=one&name=a.log', b' Entering Gaussian System, Link 0=g16\n')
        with unittest.mock.patch.object(qp, 'browser', lambda: ''):
            before = saved()
            for data in ({'spec': {'uploaded': 'one'}}, {'spec': {'uploaded': 'nothing'}}, {'spec': {'folder': self.at('nowhere')}}, {'spec': [1, 2]}, {'spec': 'text'}):
                status, got = self.ask('/api/paper', data)
                self.assertEqual((status, 'went wrong inside' in got['error']), (400, False), got)
                self.assertEqual(saved(), before)

    def test_a_page_that_is_closed_too_early(self):
        """Nothing of this belongs into the terminal."""
        self.reaction()
        with contextlib.redirect_stderr(io.StringIO()) as said:
            for head, body in (('POST /api/paper', json.dumps({'spec': {'folder': self.dir}})), ('POST /api/upload?name=a.log', 'x'), ('GET /?t=%s' % self.server.token, '')):
                for size in (len(body), 9000):                      # gone before the answer, gone in the middle of the question
                    with socket.create_connection(self.server.server_address) as s:
                        s.setsockopt(socket.SOL_SOCKET, socket.SO_LINGER, struct.pack('ii', 1, 0))
                        s.sendall(('%s HTTP/1.1\r\nHost: 127.0.0.1\r\nX-Token: %s\r\nContent-Length: %d\r\n\r\n%s' % (head, self.server.token, size, body)).encode())
            self.assertEqual(self.ask('/api/folder', {'path': self.dir})[0], 200)
            time.sleep(.5)
        self.assertEqual(said.getvalue(), '')

    def test_uploads_stay_in_their_own_folder(self):
        path = gau(self.at('a.log'), -76.4)
        for name in ('../../escaped.log', '/etc/escaped.log', 'a/../../../escaped.log', '..\\..\\escaped.log', 'C:/escaped.log'):
            status, got = self.upload(name, path)
            if status == 200:
                self.assertTrue(os.path.realpath(got['path']).startswith(os.path.realpath(self.server.folder) + os.sep), got)

    def test_word_file_with_pictures_drawn_by_the_browser(self):
        self.ask('/api/paper', {'spec': {'folder': self.reaction()}})
        dot = qp.BLANK
        status, data = self.ask('/api/export', {'kind': 'docx', 'png': [dot, dot]}, raw=True)
        self.assertEqual((status, data[:2]), (200, b'PK'))

    def test_pictures_that_the_page_could_not_draw(self):
        """A browser may hand out nothing. Then the one of this computer draws them, and if there is none, the file is whole all the same."""
        self.ask('/api/paper', {'spec': {'folder': self.reaction()}})
        sign, blank = b'\x89PNG\r\n\x1a\n', base64.b64decode(qp.BLANK)
        for png in (['', ''], [qp.BLANK, ''], ['AAAA', 'AAAA']):
            for own, want in (([], {blank}), ([sign + b'1', sign + b'2'], {sign + b'1', sign + b'2'})):
                with unittest.mock.patch.object(qp, 'browser', lambda: 'chrome' if own else ''), unittest.mock.patch.object(qp, 'pngs', lambda _: own):
                    data = self.ask('/api/export', {'kind': 'docx', 'png': png}, raw=True)[1]
                with zipfile.ZipFile(io.BytesIO(data)) as z:
                    self.assertEqual({z.read(x) for x in z.namelist() if x.endswith('.png')}, want, png)
                self.assertEqual('No PNG figures' in urllib.parse.unquote(self.head.get('X-Notes', '')), not own)

    def test_every_page_takes_home_what_it_shows(self):
        """A copy of a browser tab has the same name as the tab, and the program forgets the oldest of many tabs."""
        def title(got):
            data = json.loads(self.ask('/api/export', {'kind': 'json', 'n': got['n'], 'spec': got['spec']}, raw=True)[1])
            return data['title']
        one = self.ask('/api/paper', {'spec': {'folder': self.reaction(), 'title': 'One'}})[1]
        two = self.ask('/api/paper', {'spec': dict(one['spec'], title='Two')})[1]
        self.assertEqual([title(x) for x in (one, two, one, one, two)], ['One', 'Two', 'One', 'One', 'Two'])
        self.server.tabs.clear()
        self.ask('/api/paper', {'spec': dict(one['spec'], title='Three')})
        self.assertEqual([title(x) for x in (one, two)], ['One', 'Two'])
        self.server.tabs.clear()
        self.assertEqual(title(two), 'Two')

    def test_the_page_prints_by_itself_when_the_browser_does_not_start(self):
        self.ask('/api/paper', {'spec': {'folder': self.reaction()}})
        with unittest.mock.patch.object(qp, 'browser', lambda: sys.executable):
            status, got = self.ask('/api/export', {'kind': 'pdf'})
        self.assertEqual((status, got['print']), (400, True))
        self.assertEqual(self.ask('/api/export', {'kind': 'tiff'})[1]['print'], False)

    def test_the_archive_is_complete_when_the_disk_lists_a_folder_late(self):
        self.ask('/api/paper', {'spec': {'folder': self.reaction()}})
        listed = lambda *a, **k: []                                 # as a network disk answers right after the files were written
        with unittest.mock.patch.object(qp, 'browser', lambda: ''), unittest.mock.patch.object(qp, 'files_below', listed), \
                unittest.mock.patch.object(os, 'listdir', listed):
            data = self.ask('/api/export', {'kind': 'zip'}, raw=True)[1]
        with zipfile.ZipFile(io.BytesIO(data)) as z:
            names = {x.partition('/')[2] for x in z.namelist()}
        self.assertEqual(names, {'paper.docx', 'paper.html', 'paper.json', 'numbers.csv', 'structures.xyz', 'figures/Figure_1.svg', 'figures/Figure_2.svg'})

    def test_what_is_missing_in_the_archive_is_said(self):
        self.ask('/api/paper', {'spec': {'folder': self.reaction()}})
        with unittest.mock.patch.object(qp, 'browser', lambda: sys.executable):
            status, _ = self.ask('/api/export', {'kind': 'zip'}, raw=True)
        self.assertEqual(status, 200)
        self.assertIn('No PDF', urllib.parse.unquote(self.head.get('X-Notes', '')))

    def test_the_example_is_offered_when_it_is_there(self):
        for folder, there in ((self.reaction(), True), (self.at('nowhere'), False)):
            with unittest.mock.patch.object(qp, 'EXAMPLE', folder):
                page = self.ask('/?t=' + self.server.token, raw=True)[1].decode()
            self.assertEqual(json.dumps(folder) in page, there)

    def test_options_count_in_the_window_as_on_the_command_line(self):
        numbers, file = {'energy': 'G', 'unit': 'kcal/mol', 'states': {'R': 0, 'TS': 10, 'P': -5}}, self.at('numbers.json')
        with open(file, 'w', encoding='utf-8') as f:
            json.dump(numbers, f)
        for source in (file, numbers):
            got = self.ask('/api/paper', qp.opening(source, {'unit': 'kJ/mol'}))[1]
            self.assertEqual([s['value'] for s in got['sets'][0]['states']], ['0.0', '41.8', '−20.9'])
        folder = self.reaction()
        for source in (folder, {'files': [folder]}):
            got = self.ask('/api/paper', dict(qp.opening(source, {'unit': 'kJ/mol', 'title': 'Mine'}), new=True))[1]
            self.assertEqual((got['sets'][0]['unit'], got['spec']['title']), ('kJ/mol', 'Mine'))
        self.assertEqual(qp.opening(None, {'unit': 'kJ/mol'}), {'path': os.getcwd(), 'options': {'unit': 'kJ/mol'}})

    def test_uploads_are_deleted_when_the_server_stops(self):
        self.upload('a.log', gau(self.at('a.log'), -76.4))
        folder = self.server.folder
        self.assertTrue(os.path.isdir(folder))
        self.server.close()
        self.assertFalse(os.path.exists(folder))

    def test_the_start_does_not_wait_for_the_network(self):
        """The name of this computer is not needed, and a Mac may take half a minute to find it."""
        with unittest.mock.patch.object(socket, 'getfqdn') as slow:
            qp.Server(0).server_close()
        slow.assert_not_called()

    def test_two_windows_at_the_same_time(self):
        def start(*arguments):
            program = subprocess.Popen([sys.executable, '-u', qp.__file__, '--gui', *arguments], stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, env=env)
            self.addCleanup(program.communicate)
            self.addCleanup(program.kill)
            return next((re.search(r':(\d+)/', x).group(1) for x in program.stdout if 'http://' in x), None), program
        env = dict({k: v for k, v in os.environ.items() if k not in ('DISPLAY', 'WAYLAND_DISPLAY', 'SSH_CONNECTION')}, BROWSER=NO_BROWSER, TMPDIR=self.dir, TEMP=self.dir, TMP=self.dir)
        ports = [start()[0], start()[0]]
        self.assertNotIn(None, ports)
        self.assertNotEqual(*ports)
        port, program = start('--port', ports[0])               # a port that was asked for is not exchanged for another
        self.assertEqual((port, program.wait(20)), (None, 2))

    @unittest.skipIf(os.name == 'nt', 'Windows has no such signals')
    def test_nothing_is_left_when_the_terminal_is_closed(self):
        for name in ('SIGINT', 'SIGTERM', 'SIGHUP'):
            place = self.at(name)
            os.makedirs(place)
            env = {k: v for k, v in os.environ.items() if k not in ('DISPLAY', 'WAYLAND_DISPLAY', 'SSH_CONNECTION')}
            with subprocess.Popen([sys.executable, '-u', qp.__file__], stdout=subprocess.PIPE, text=True, env=dict(env, TMPDIR=place, BROWSER=NO_BROWSER)) as program:
                next(x for x in program.stdout if 'Ctrl+C' in x)
                self.assertEqual(len(os.listdir(place)), 1)
                program.send_signal(getattr(signal, name))
                program.communicate(timeout=20)
            self.assertEqual((os.listdir(place), program.returncode), ([], 0), name)

    def test_ctrl_c_works_as_before_when_the_window_is_done(self):
        """For who opens the window from Python and goes on working there."""
        before = [signal.getsignal(x) for x in (signal.SIGINT, signal.SIGTERM)]
        with unittest.mock.patch.object(qp.Server, 'serve_forever', lambda server: signal.raise_signal(signal.SIGINT)), \
                unittest.mock.patch.object(qp.webbrowser, 'open'), contextlib.redirect_stdout(io.StringIO()):
            self.assertEqual(qp.serve(), 0)
        self.assertEqual([signal.getsignal(x) for x in (signal.SIGINT, signal.SIGTERM)], before)

    def test_ctrl_c_works_from_the_moment_that_it_is_offered(self):
        """A signal that comes while a thread starts breaks a lock of Python 3.10, so the browser is opened before the line about Ctrl+C."""
        said, late = io.StringIO(), []

        class Thread(threading.Thread):
            def start(self):
                late.append('Ctrl+C' in said.getvalue())
                super().start()
        with unittest.mock.patch.object(qp.Server, 'serve_forever', lambda server: None), unittest.mock.patch.object(qp.webbrowser, 'open'), \
                unittest.mock.patch.object(qp.threading, 'Thread', Thread), unittest.mock.patch.dict(os.environ, BROWSER=NO_BROWSER), contextlib.redirect_stdout(said):
            qp.serve()
        self.assertEqual((late, 'Ctrl+C stops it.' in said.getvalue()), ([False], True))

    @unittest.skipUnless(os.name == 'nt', 'a terminal of Windows')
    def test_nothing_is_left_when_the_window_of_the_terminal_is_closed(self):
        ask = 'import os, qm2paper as qp; s = qp.Server(0)\nwith qp.end_with_the_terminal(s): print([(s.closed(k), os.path.isdir(s.folder)) for k in (0, 1, 2)])'
        said = subprocess.run([sys.executable, '-c', ask], stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, cwd=os.path.dirname(HERE)).stdout
        self.assertEqual(said.strip(), '[(0, True), (0, True), (0, False)]')          # 2: the window is being closed


if __name__ == '__main__':
    unittest.main()
