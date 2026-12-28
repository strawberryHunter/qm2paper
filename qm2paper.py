#!/usr/bin/env python3
"""QM2Paper: a folder of quantum chemistry outputs in, a paper out.

  qm2paper                   open the browser interface
  qm2paper FOLDER            write the paper for FOLDER (PDF, Word, HTML, CSV, JSON)
  qm2paper table.csv         the same for a table of numbers, such as a PMF along a CV
  qm2paper input.json        the same, with names, order and text taken from a JSON file

  >>> import qm2paper
  >>> qm2paper.run({"folder": "butane", "title": "Conformers of n-butane"})

Reads Gaussian, ORCA, NWChem, Psi4, QUICK and xTB outputs, and tables as CSV or Excel files.
Needs Python 3.8 or newer and nothing else.
"""
import argparse
import base64
import contextlib
import copy
import csv
import datetime
import difflib
import fnmatch
import functools
import getpass
import glob
import gzip
import hashlib
import html
import http.server
import io
import itertools
import json
import locale
import math
import os
import pathlib
import posixpath
import re
import secrets
import shutil
import signal
import socket
import socketserver
import stat
import struct
import subprocess
import sys
import tempfile
import threading
import time
import traceback
import unicodedata
import urllib.parse
import webbrowser
import zipfile
import zlib
from bisect import bisect_right
from collections import Counter, namedtuple
from html.parser import HTMLParser
from xml.etree import ElementTree

__version__ = '1.2.0'

EH_KCAL = 627.5094740631          # CODATA 2018
EH_KJ = 2625.4996394799
EH_EV = 27.211386245988
KB_EH = 3.166811563e-6            # Boltzmann constant, hartree per kelvin
BOHR = 0.529177210903


# ---------------------------------------------------------------- numbers and text

Src = namedtuple('Src', 'file line text')
Solvent = namedtuple('Solvent', 'model name eps')


class Num(float):
    """A number that knows the line it was read from, or the numbers it was worked out from."""
    __slots__ = ('src', 'how', 'parts', 'unit')

    def __new__(cls, value, src=None, how='', parts=(), unit=''):
        x = float.__new__(cls, value)
        x.src, x.how, x.parts, x.unit = src, how, tuple(parts), unit          # unit: of a number typed into the input
        return x

    @property
    def sources(self):
        """(file, line, text) of every value that was read to get this one."""
        return [y.src for y in leaves(self)]


REAL = re.compile(r'[-+]?\d+\.\d*(?:[DdEe][-+]?\d+)?')


def real(s):
    return float(s.replace('D', 'E').replace('d', 'e'))


class Text:
    """An output file held as bytes. Values are found by anchor words, so size hardly matters."""

    def __init__(self, path):
        self.path = path
        with (gzip.open if str(path).endswith('.gz') else open)(path, 'rb') as f:
            self.b = f.read()
        if self.b[:2] in (b'\xff\xfe', b'\xfe\xff'):        # PowerShell's ">" writes UTF-16
            self.b = self.b.decode('utf-16').encode()
        self._at, self._no = [0], [1]

    def lineno(self, pos):
        i = bisect_right(self._at, pos) - 1
        n = self._no[i] + self.b.count(b'\n', self._at[i], pos)
        if pos - self._at[i] > 2000:
            self._at.insert(i + 1, pos)
            self._no.insert(i + 1, n)
        return n

    def line(self, pos):
        a = self.b.rfind(b'\n', 0, pos) + 1
        z = self.b.find(b'\n', pos)
        return self.b[a:z if z >= 0 else len(self.b)].decode('utf-8', 'replace').rstrip()

    def src(self, pos):
        return Src(self.path, self.lineno(pos), self.line(pos).strip()[:160])

    def num(self, pos, value):
        return Num(real(value) if isinstance(value, str) else value, self.src(pos))


class Part:
    """A stretch of a file: one job, or all of it."""

    def __init__(self, t, lo=0, hi=None):
        self.t, self.lo, self.hi = t, lo, len(t.b) if hi is None else hi

    def __contains__(self, word):
        return self.first(word) >= 0

    def first(self, word, start=None):
        return self.t.b.find(word, self.lo if start is None else start, self.hi)

    def last(self, word):
        return self.t.b.rfind(word, self.lo, self.hi)

    def all(self, *words):
        out = []
        for w in words:
            p = self.first(w)
            while p >= 0:
                out.append((p, w))
                p = self.first(w, p + len(w))
        return sorted(out)

    def rows(self, pos, skip=0):
        """Lines after the one holding pos, as (position, text)."""
        b = self.t.b
        p = b.find(b'\n', pos) + 1
        while 0 < p < self.hi:
            z = b.find(b'\n', p)
            z = self.hi if z < 0 else z
            if skip:
                skip -= 1
            else:
                yield p, b[p:z].decode('utf-8', 'replace').rstrip()
            p = z + 1

    def get(self, word, pattern, which='last', kind=float):
        """The value matched by pattern on the first or last line holding word."""
        p = self.last(word) if which == 'last' else self.first(word)
        while p >= 0:
            m = re.search(pattern, self.t.line(p))
            if m:
                return self.t.num(p, m.group(1)) if kind is float else kind(m.group(1))
            p = self.t.b.rfind(word, self.lo, p) if which == 'last' else self.first(word, p + 1)
        return None


# ---------------------------------------------------------------- names of methods and basis sets

ELEMENTS = ('X H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn Ga Ge As Se Br Kr '
            'Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe Cs Ba La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu '
            'Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi Po At Rn Fr Ra Ac Th Pa U Np Pu Am Cm Bk Cf Es Fm Md No Lr').split()

# key: (name to print, rank for "which single point is the better one", references)
METHODS = {
    'gfnff': ('GFN-FF', 0, 'gfnff'), 'gfn1xtb': ('GFN1-xTB', 0, 'gfn1'), 'gfn2xtb': ('GFN2-xTB', 0, 'gfn2'),
    'am1': ('AM1', 0, 'am1'), 'pm3': ('PM3', 0, 'pm3'), 'pm6': ('PM6', 0, 'pm6'), 'pm7': ('PM7', 0, 'pm7'),
    'hf': ('HF', 1, ''), 'scf': ('HF', 1, ''), 'hf3c': ('HF-3c', 1, 'hf3c'),
    'svwn': ('SVWN', 2, 'slater vwn'), 'svwn5': ('SVWN', 2, 'slater vwn'), 'lsda': ('SVWN', 2, 'slater vwn'),
    'blyp': ('BLYP', 2, 'b88 lyp'), 'bp86': ('BP86', 2, 'b88 p86'), 'bp': ('BP86', 2, 'b88 p86'),
    'pbe': ('PBE', 2, 'pbe'), 'pbepbe': ('PBE', 2, 'pbe'), 'revpbe': ('revPBE', 2, 'revpbe'), 'rpbe': ('RPBE', 2, 'rpbe'),
    'pw91': ('PW91', 2, 'pw91x'), 'pw91pw91': ('PW91', 2, 'pw91x'), 'olyp': ('OLYP', 2, 'optx lyp'),
    'mpwpw': ('mPWPW91', 2, 'mpw pw91x'), 'mpwpw91': ('mPWPW91', 2, 'mpw pw91x'),
    'b97d': ('B97-D', 2, 'b97d'), 'b97d3': ('B97-D3', 2, 'b97d d3bj'), 'b973c': ('B97-3c', 2, 'b973c'),
    'tpss': ('TPSS', 2, 'tpss'), 'tpsstpss': ('TPSS', 2, 'tpss'), 'tpssh': ('TPSSh', 2, 'tpssh'),
    'r2scan': ('r²SCAN', 2, 'r2scan'), 'r2scan3c': ('r²SCAN-3c', 2, 'r2scan3c'),
    'scan': ('SCAN', 2, 'scan'), 'scanfunc': ('SCAN', 2, 'scan'), 'r2scanh': ('r²SCANh', 2, 'r2scan r2scan0'),
    'r2scan0': ('r²SCAN0', 2, 'r2scan r2scan0'), 'r2scan50': ('r²SCAN50', 2, 'r2scan r2scan0'), 'tpss0': ('TPSS0', 2, 'tpss tpss0'),
    'b97mv': ('B97M-V', 2, 'b97mv'), 'b97md3bj': ('B97M-D3(BJ)', 2, 'b97mv wb97d3bj'), 'b97md4': ('B97M-D4', 2, 'b97mv wb97d4'),
    'm05': ('M05', 2, 'm05'), 'm06hf': ('M06-HF', 2, 'm06hf'), 'm08hx': ('M08-HX', 2, 'm08hx'), 'm11': ('M11', 2, 'm11'), 'm11l': ('M11-L', 2, 'm11l'),
    'mn12l': ('MN12-L', 2, 'mn12l'), 'b98': ('B98', 2, 'b98'), 'b972': ('B97-2', 2, 'b972'), 'bmk': ('BMK', 2, 'bmk'),
    'm06l': ('M06-L', 2, 'm06l'), 'm06': ('M06', 2, 'm06'), 'm062x': ('M06-2X', 2, 'm06'), 'm052x': ('M05-2X', 2, 'm052x'),
    'mn15': ('MN15', 2, 'mn15'), 'mn15l': ('MN15-L', 2, 'mn15l'),
    'b3lyp': ('B3LYP', 2, 'b3 lyp stephens'), 'b3lypg': ('B3LYP', 2, 'b3 lyp stephens'),
    'b3pw91': ('B3PW91', 2, 'b3 pw91'), 'b3p86': ('B3P86', 2, 'b3 p86'), 'bhandhlyp': ('BHandHLYP', 2, 'bhh lyp'), 'bhlyp': ('BHandHLYP', 2, 'bhh lyp'),
    'b1lyp': ('B1LYP', 2, 'b88 lyp'), 'o3lyp': ('O3LYP', 2, 'optx o3lyp lyp'), 'x3lyp': ('X3LYP', 2, 'x3lyp'),
    'mpw1pw': ('mPW1PW91', 2, 'mpw'), 'mpw1pw91': ('mPW1PW91', 2, 'mpw'),
    'pbe0': ('PBE0', 2, 'pbe0'), 'pbe1pbe': ('PBE0', 2, 'pbe0'), 'revpbe0': ('revPBE0', 2, 'revpbe pbe0'), 'revpbe38': ('revPBE38', 2, 'revpbe pbe0'), 'pbeh3c': ('PBEh-3c', 2, 'pbeh3c'),
    'hse06': ('HSE06', 2, 'hse hse06'), 'hseh1pbe': ('HSE06', 2, 'hse hse06'), 'pw6b95': ('PW6B95', 2, 'pw6b95'), 'pw6b95d3': ('PW6B95-D3(BJ)', 2, 'pw6b95 d3 d3bj'),
    'camb3lyp': ('CAM-B3LYP', 2, 'cam'), 'lcwpbe': ('LC-ωPBE', 2, 'lcwpbe'), 'lcwhpbe': ('LC-ωHPBE', 2, 'lcwhpbe'), 'lcblyp': ('LC-BLYP', 2, 'lcblyp'), 'apfd': ('APFD', 2, 'apfd'),
    'wb97': ('ωB97', 2, 'wb97x'), 'wb97x': ('ωB97X', 2, 'wb97x'), 'wb97xd': ('ωB97X-D', 2, 'wb97xd'), 'wb97xd3': ('ωB97X-D3', 2, 'wb97xd3'),
    'wb97xd3bj': ('ωB97X-D3(BJ)', 2, 'wb97xv wb97d3bj'), 'wb97xd4': ('ωB97X-D4', 2, 'wb97xv wb97d4'),
    'wb97xv': ('ωB97X-V', 2, 'wb97xv'), 'wb97mv': ('ωB97M-V', 2, 'wb97mv'),
    'wb97md3bj': ('ωB97M-D3(BJ)', 2, 'wb97mv wb97d3bj'), 'wb97md4': ('ωB97M-D4', 2, 'wb97mv wb97d4'),
    'wb97x3c': ('ωB97X-3c', 2, 'wb97x3c'),
    'b2plyp': ('B2PLYP', 3, 'b2plyp'), 'b2plypd': ('B2PLYP-D', 3, 'b2plyp b2plypd'), 'b2plypd3': ('B2PLYP-D3(BJ)', 3, 'b2plyp d3 d3bj'),
    'mpw2plyp': ('mPW2PLYP', 3, 'mpw2plyp'), 'mpw2plypd': ('mPW2PLYP-D', 3, 'mpw2plyp b2plypd'), 'b2gpplyp': ('B2GP-PLYP', 3, 'b2gpplyp'), 'pwpb95': ('PWPB95', 3, 'pwpb95'),
    'dsdblyp': ('DSD-BLYP', 3, 'dsdblyp'), 'dsdpbep86': ('DSD-PBEP86', 3, 'dsdpbep86'), 'revdsdpbep86': ('revDSD-PBEP86', 3, 'revdsd'), 'pbe0dh': ('PBE0-DH', 3, 'pbe0dh'),
    'pbeqidh': ('PBE-QIDH', 3, 'pbeqidh'), 'wb2plyp': ('ωB2PLYP', 3, 'wb2plyp'), 'wb2gpplyp': ('ωB2GP-PLYP', 3, 'wb2plyp'),
    'mp2': ('MP2', 3, 'mp2'), 'dlpnomp2': ('DLPNO-MP2', 3, 'mp2'), 'scsmp2': ('SCS-MP2', 3, 'scsmp2'), 'oomp2': ('OO-MP2', 3, 'mp2 oomp2'),
    'mp3': ('MP3', 3, 'mp3'), 'mp4': ('MP4', 4, 'mp4'), 'mp4(sdtq)': ('MP4', 4, 'mp4'), 'mp4(sdq)': ('MP4(SDQ)', 4, 'mp4'), 'mp4(dq)': ('MP4(DQ)', 4, 'mp4'), 'mp5': ('MP5', 4, ''),
    'casscf': ('CASSCF', 2, 'casscf'), 'nevpt2': ('NEVPT2', 4, 'nevpt2'), 'scnevpt2': ('SC-NEVPT2', 4, 'nevpt2'), 'ficnevpt2': ('FIC-NEVPT2', 4, 'nevpt2'),
    'ccd': ('CCD', 4, ''), 'cisd': ('CISD', 4, ''), 'bd': ('BD', 4, ''), 'bd(t)': ('BD(T)', 5, ''),
    'ccsd': ('CCSD', 4, 'ccsd'), 'dlpnoccsd': ('DLPNO-CCSD', 4, 'dlpno'), 'qcisd': ('QCISD', 4, 'qcisd'),
    'ccsd(t)': ('CCSD(T)', 5, 'ccsd ccsdt'), 'dlpnoccsd(t)': ('DLPNO-CCSD(T)', 5, 'dlpno dlpnot'),
    'dlpnoccsd(t1)': ('DLPNO-CCSD(T1)', 5, 'dlpno dlpnot1'), 'qcisd(t)': ('QCISD(T)', 5, 'qcisd'),
    'cbs4m': ('CBS-4M', 6, 'cbsqb3b'), 'cbsqb3': ('CBS-QB3', 6, 'cbsqb3 cbsqb3b'), 'rocbsqb3': ('ROCBS-QB3', 6, 'cbsqb3'), 'cbsapno': ('CBS-APNO', 6, 'cbsapno'), 'w1u': ('W1U', 6, ''), 'w1bd': ('W1BD', 6, ''),
    'g3': ('G3', 6, 'g3'), 'g3b3': ('G3B3', 6, 'g3 g3b3'), 'g3mp2': ('G3(MP2)', 6, 'g3mp2'), 'g3mp2b3': ('G3(MP2)B3', 6, 'g3mp2 g3b3'), 'g4': ('G4', 6, 'g4'), 'g4mp2': ('G4(MP2)', 6, 'g4mp2'),
}
for k, (name, rank, refs) in list(METHODS.items()):         # the forms that ORCA and Psi4 know: RI-B2PLYP, OO-RI-MP2, F12-RI-MP2, DLPNO-CCSD(T)-F12
    if rank == 3 and not name.startswith('DLPNO'):
        METHODS['ri' + k] = 'RI-' + name, rank, refs
        METHODS['dlpno' + k] = 'DLPNO-' + name, rank, refs
    if k[-3:] in ('mp2', 'csd', '(t)', 't1)') and rank != 6:
        for form in ('%sf12', 'f12%s', '%sf12ri'):
            METHODS[form % k] = name + '-F12', rank, refs + (' dlpnof12' if 'DLPNO' in name else ' f12')
METHODS.update(oorimp2=('OO-RI-MP2', 3, 'mp2 oomp2'), rimp2f12=('RI-MP2-F12', 3, 'mp2 f12'), f12rimp2=('RI-MP2-F12', 3, 'mp2 f12'))
for k, same in (('xtb', 'gfn2xtb'), ('xtb2', 'gfn2xtb'), ('xtb1', 'gfn1xtb'), ('xtbff', 'gfnff'), ('mp4sdtq', 'mp4'), ('mp4sdq', 'mp4(sdq)'), ('mp4dq', 'mp4(dq)'),
                ('dsdpbep862013', 'dsdpbep86'), ('revdsdpbep862021', 'revdsdpbep86'), ('dsdblyp2013', 'dsdblyp')):
    METHODS[k] = METHODS[same]
DISPERSION = {'gd2': 'D2', 'd2': 'D2', 'gd3': 'D3', 'd3': 'D3', 'd3zero': 'D3', 'd30': 'D3', 'd3zero2b': 'D3', 'd32b': 'D3',
              'gd3bj': 'D3(BJ)', 'd3bj': 'D3(BJ)', 'd3bj2b': 'D3(BJ)', 'd4': 'D4', 'vdw2': 'D2', 'vdw3': 'D3', 'vdw4': 'D3(BJ)'}


def squash(s):
    return re.sub(r'[^a-z0-9()]', '', s.lower())


def method_key(word):
    """Look a method up; an R, U or RO in front only says how the spins are treated."""
    k = squash(word)
    for cut in ('', 'ro', 'r', 'u'):
        if k.startswith(cut) and k[len(cut):] in METHODS:
            return k[len(cut):], cut
    return None, ''


def split_dispersion(name):
    """'B3LYP-D3BJ' -> ('B3LYP', 'D3(BJ)'), but 'wB97X-D3' is a functional of its own."""
    if method_key(name)[0]:
        return name, ''
    m = re.match(r'(.+?)[-_ ]?(d3zero2b|d3bj2b|d3zero|d3bj|d3\(bj\)|d32b|d2|d3|d4)$', name.strip(), re.I)
    if m and method_key(m.group(1))[0]:
        return m.group(1), DISPERSION[re.sub(r'[()]', '', m.group(2).lower())]
    return name, ''


def basis_name(s):
    s = s.strip().strip('"\'')
    k = s.lower().replace(' ', '')
    m = re.fullmatch(r'(\d-\d+\+*)g(\*{1,2}|\(.*\))?', k)
    if m:
        return m.group(1) + 'G' + {None: '', '*': '(d)', '**': '(d,p)'}.get(m.group(2), m.group(2))
    m = re.fullmatch(r'(ma-)?(zora-|dkh-)?def2-?(m?)(.+)', k)
    if m:
        return (m.group(1) or '') + (m.group(2) or '').upper() + 'def2-' + m.group(3) + m.group(4).upper().replace('(-F)', '(-f)')
    m = re.fullmatch(r'(aug-|jul-|jun-|may-)?cc-p(w?)(c?)v(.+)', k)
    if m:
        return (m.group(1) or '') + 'cc-p' + m.group(2) + m.group(3).upper() + 'V' + m.group(4).upper()
    if re.fullmatch(r'sto-\dg|lanl2dz|lanl2tz|sdd|tzvp|tzvpp|svp|qzvp|sddall|cep-121g', k):
        return k.upper()
    return s


def hill(symbols):
    """Molecular formula with C and H first."""
    n = Counter(symbols)
    order = [e for e in ('C', 'H') if e in n] if 'C' in n else []
    order += sorted(e for e in n if e not in order)
    return ''.join(e + (str(n[e]) if n[e] > 1 else '') for e in order)


# ---------------------------------------------------------------- one job of one output file

class Job:
    """What one calculation says about itself."""

    def __init__(self, t, program):
        self.file, self.program, self.n = t.path, program, 1
        self.place = t.path                      # with '#2' behind it if the file holds jobs on several structures
        self.part, self.start = 0, []            # which structure of the file it is, and the coordinates it began with
        self.version = self.route = self.basis = self.disp = self._formula = ''
        self.key, self.spin, self.name = None, '', ''
        self.basis_by = []                       # [(basis, [elements])] when elements differ
        self.nbf = self.solvent = self.charge = self.mult = self.converged = self.error = None
        self.route_src = self.level_src = self.solvent_src = self.charge_src = None
        self.E = self.E0 = self.H = self.G = self.ZPE = self.dH = self.dG = self.S = self.T = self.P = None
        self.homo = self.lumo = self.s2 = None
        self.freqs, self.ir, self.steps, self.atoms = [], [], [], []
        self.atoms_line = None
        self.opt = self.freq = self.ts = self.done = self.qrrho = False
        self.citation, self.counterpoise = '', False
        self.special = ''                        # scan, IRC, TD-DFT ...: not a stationary point
        self.frozen = 0

    def set_method(self, word):
        word, disp = split_dispersion(word)
        self.disp = self.disp or disp
        self.key, spin = method_key(word)
        self.spin = spin if spin in ('u', 'ro') else self.spin
        self.name = METHODS[self.key][0] if self.key else word

    @property
    def method(self):
        return self.name

    @property
    def recipe(self):
        """Whether the method is a composite one, with geometry, frequencies and basis sets of its own."""
        return self.key is not None and METHODS[self.key][1] == 6

    @property
    def formula(self):
        return hill(a[0] for a in self.atoms) if self.atoms else self._formula

    @property
    def nimag(self):
        return sum(f < 0 for f in self.freqs)

    @property
    def level(self):
        """Everything two jobs must share before their energies may be compared."""
        return (self.name, self.disp, self.basis, self.nbf, self.solvent)

    def finish(self):
        """Fill in what the program left to the reader, saying how."""
        if len(self.ir) != len(self.freqs):                      # an intensity too large to be printed: which one it is cannot be told
            self.ir = []
        if self.E is None:
            return self
        if self.dH is None and self.H is not None:
            self.dH = Num(self.H - self.E, how='H − E', parts=(self.H, self.E))
        if self.H is None and self.dH is not None:
            self.H = Num(self.E + self.dH, how='E + thermal correction to H', parts=(self.E, self.dH))
        if self.G is None and self.dG is not None:
            self.G = Num(self.E + self.dG, how='E + thermal correction to G', parts=(self.E, self.dG))
        if self.G is None and self.dH is not None and self.S is not None and self.T:
            self.G = Num(self.E + self.dH - self.T * self.S / 1000 / EH_KCAL,
                         how='E + thermal correction to H − T·S', parts=(self.E, self.dH, self.T, self.S))
        if self.dG is None and self.G is not None:
            self.dG = Num(self.G - self.E, how='G − E', parts=(self.G, self.E))
        if self.E0 is None and self.ZPE is not None:
            self.E0 = Num(self.E + self.ZPE, how='E + ZPE', parts=(self.E, self.ZPE))
        return self


# ---------------------------------------------------------------- Gaussian

def read_gaussian(t):
    whole, starts = Part(t), []
    for p, _ in whole.all(b'\n #'):
        above = t.b[t.b.rfind(b'\n', 0, p) + 1:p].strip()
        if above and not above.strip(b'-'):
            starts.append(p + 1)
    v = re.search(rb'^ Gaussian (\d+), (Revision [\w.]+)', t.b[:400000], re.M)
    cite = gaussian_citation(whole)
    jobs, parts, out = [], [], []
    for i, lo in enumerate(starts or [0]):
        s = Part(t, lo, starts[i + 1] if i + 1 < len(starts) else None)
        j = Job(t, 'Gaussian ' + v.group(1).decode() if v else 'Gaussian')
        j.version, j.n, j.citation = v.group(2).decode() if v else '', i + 1, cite
        gaussian_job(s, j, jobs[-1] if jobs else None)
        jobs.append(j.finish())
        parts.append(s)
    k = 0
    while k < len(jobs):
        end = k + 1
        if jobs[k].recipe:
            end = next((i for i in range(k, len(jobs)) if b'(0 K)=' in parts[i]), len(jobs) - 1) + 1
        out.append(composite(jobs[k:end], parts[k:end]) if jobs[k].recipe else jobs[k])
        k = end
    return out


def gaussian_citation(s):
    """Gaussian prints how it wants to be cited; turn that into the style of the other references."""
    text = ''
    p = s.first(b' Cite this work as:')
    for _, row in s.rows(p) if p >= 0 else ():
        if not row.strip():
            break
        text += row.strip() + ' '
    m = re.match(r'(Gaussian \S+), (Revision \S+), (.*?),? and (.+?), Gaussian, Inc\., Wallingford,? CT, (\d{4})\.', text)
    if not m:
        return ''
    who = []
    for x in (m.group(3) + ', ' + m.group(4)).split(', '):
        if x == 'Jr.':
            who[-1] += ', Jr.'
        else:
            first, _, last = x.rpartition(' ')
            who.append('%s, %s' % (last, first))
    return '%s; et al. *%s*, %s; Gaussian, Inc.: Wallingford, CT, %s.' % ('; '.join(who[:10]), m.group(1), m.group(2), m.group(5))


def gaussian_route(s):
    """The route is wrapped at a fixed width in the middle of words; put it back together."""
    width = len(s.t.line(s.lo - 2).strip()) if s.lo > 2 else 70
    out, line = '', s.t.line(s.lo)
    for _, nxt in s.rows(s.lo):
        end = not nxt.strip().strip('-')
        out += line[1:] if end else line[1:].ljust(width)
        if end:
            break
        line = nxt
    return re.sub(r'\s+', ' ', out).strip()


def bare_methods(route):
    """The route without the options of correlated methods, 'ccsd(t,full)' -> 'ccsd(t)' and 'mp2=full' -> 'mp2', and whether all electrons were correlated."""
    full = []

    def bare(m):
        options = re.split(r'[(),= ]+', m.group(2))
        full.extend(x for x in options if x == 'full')
        kind = next((x for x in ('t', 'sdtq', 'sdq', 'dq') if x in options), '')
        return m.group(1) + ('(%s)' % kind if kind else '')

    route = re.sub(r'(?<![\w-])((?:ro|[ru])?(?:mp[2-5]|ccsd|qcisd|cisd|ccd|bd|casscf)(?:sdtq|sdq|dq)?)(?![a-z\d])((?:=?\([^()]*\)|=\w+)*)', bare, route)
    return route, bool(full)


def oniom(route):
    """'oniom(b3lyp/6-31g(d):uff)=embedcharge' -> 'ONIOM(B3LYP/6-31G(d):UFF)' and the method of the first layer."""
    m, deep, layers = re.search(r'\boniom\s*=?\s*\(', route), 1, []
    if not m:
        return '', None
    end = m.end()
    while end < len(route) and deep:
        deep += {'(': 1, ')': -1}.get(route[end], 0)
        end += 1
    for layer in route[m.end():end - 1].split(':'):
        method, _, basis = layer.partition('/')
        method, disp = split_dispersion(method.split('=')[0])
        key = method_key(method)[0]
        layers.append((key, (METHODS[key][0] if key else method.upper()) + ('-' + disp if disp else '') + ('/' + basis_name(basis) if basis else '')))
    return 'ONIOM(%s)' % ':'.join(x for _, x in layers), layers[0][0]


# what Gaussian writes in front of the energy of a correlated method
BEYOND_SCF = {'MP2': 'EUMP2', 'MP3': 'EUMP3', 'MP4': 'UMP4(SDTQ)', 'MP4(SDQ)': 'UMP4(SDQ)', 'MP4(DQ)': 'UMP4(DQ)', 'MP5': ' MP5',
              'CCSD(T)': 'CCSD(T)', 'QCISD(T)': 'QCISD(T)', 'BD(T)': 'BD(T)'}


def gaussian_energies(s, j, label, route):
    """All energies of the method that was asked for, in the order of the output. None of another method in their place."""
    def every(word, pattern):
        found = ((p, re.search(pattern, s.t.line(p))) for p, _ in s.all(word))
        return [s.t.num(p, m.group(1)) for p, m in found if m]

    number = r'\s*(-?[\d.]+(?:[DE][-+]\d+)?)'                    # up to Gaussian 03 the exponent may begin with E
    name = METHODS[j.key][0] if j.key else j.name
    if j.name.startswith('ONIOM'):
        return every(b'ONIOM: extrapolated energy', '=' + number)
    if name in BEYOND_SCF:
        return every(BEYOND_SCF[name].encode(), re.escape(BEYOND_SCF[name]) + r'\s*=\s*(-?\d?\.\d+[DE][+-]\d+)')
    if name in ('CCSD', 'QCISD', 'CCD', 'CISD', 'BD'):
        ends = [p for p, _ in s.all(b'SCF Done:')][1:] + [s.hi]     # one line for every cycle: the last one after each SCF counts
        rounds = (Part(s.t, a, z).get(b' E(', r' E\((?:corr|Corr|CORR)\)=' + number) for a, z in zip([s.lo] + ends, ends))
        return [x for x in rounds if x is not None]
    if b' E2(' in s:                                             # a double hybrid
        return every(b' E2(', r'E2\([^)]*\)\s*=\s*\S+\s+E\([^)]*\)\s*=\s*(\S+)')
    scf = every(b'SCF Done:', '=' + number) or (every(b' NIter=', 'Energy=' + number) if j.key and METHODS[j.key][1] == 0 else [])
    if 'counterpoise' in route:                                 # complex and fragments, one after the other
        return every(b'ounterpoise', r'orrected energy\s*=' + number) or scf[:1]
    if re.fullmatch('(?i)(r|u|ro)hf', label or '') and j.name and j.key != 'hf' or j.key and METHODS[j.key][1] == 3:
        return []
    return scf


def gaussian_job(s, j, before):
    t = s.t
    j.route, j.route_src = gaussian_route(s), t.src(s.lo)
    low = j.route.lower()
    opt = re.search(r'\bf?opt\b\s*=?\s*(\([^)]*\)|[^\s(]+)?', low)
    how = re.split(r'[(),= ]+', opt.group(1) or '') if opt else []
    j.opt, j.freq = bool(opt), bool(re.search(r'\bfreq\b', low))
    j.ts = any(w in ('ts', 'qst2', 'qst3') for w in how)
    j.special = next((name for w, name in (('irc', 'IRC path'), ('scan', 'scan'), ('td', 'TD-DFT job'), ('tda', 'TD-DFT job'),
                                          ('cis', 'excited-state job'), ('eomccsd', 'excited-state job'), ('sac-ci', 'excited-state job'), ('zindo', 'excited-state job'),
                                          ('admp', 'dynamics'), ('bomd', 'dynamics')) if re.search(r'\b%s\b' % w, low)), '')

    bare, full = bare_methods(re.sub(r'iop\([^)]*\)', ' ', low))
    layers, high = oniom(low)
    if not layers and before and before.name.startswith('ONIOM') and b'ONIOM: extrapolated energy' in s:
        layers, high = before.name, before.key
    pairs = [] if layers else re.findall(r'(?:^|[\s#])((?:[^\s=,/()#]|=?\([^)]*\))+)/((?:[^\s=,/()]|\([^)]*\))+)', bare)
    pairs.sort(key=lambda x: not method_key(split_dispersion(x[0])[0])[0])     # a method we know, else the first pair
    label = s.get(b'SCF Done:', r'E\(([^)]+(?:\([^)]*\))?)\)', kind=str)
    words = [pairs[0][0]] if pairs else [w for w in bare.split() if method_key(w)[0]]
    if not words and label:
        words = [label]
    if layers:
        j.key, j.name, j.level_src = high, layers, j.route_src
    elif words:
        j.set_method(words[0])
        j.level_src = j.route_src
        if full and j.key:
            j.name = j.name[:-1] + ',full)' if j.name.endswith(')') else j.name + '(full)'
    elif before:
        j.key, j.name, j.disp = before.key, before.name, before.disp
    if label and label.upper().startswith('U'):
        j.spin = 'u'
    d = re.search(r'empiricaldispersion=?\(?(\w+)', low) or re.search(r'\bem=(\w+)', low)
    if d:
        j.disp = DISPERSION.get(d.group(1), d.group(1).upper())
    elif before and 'genchk' in low and before.key == j.key:      # the second step of "opt freq" does not repeat it
        j.disp = before.disp

    j.charge, j.mult = (before.charge, before.mult) if before else (None, None)
    p = s.first(b' Multiplicity =')
    m2 = re.search(r'Charge =\s*(-?\d+)\s+Multiplicity =\s*(\d+)', t.line(p)) if p >= 0 else None
    if m2:
        j.charge, j.mult, j.charge_src = int(m2.group(1)), int(m2.group(2)), t.src(p)
    j._formula = (s.get(b' Stoichiometry ', r'Stoichiometry\s+([A-Za-z0-9]+)', kind=str) or '')
    j.counterpoise = 'counterpoise' in low                      # the complex comes first, then its fragments
    j.nbf = s.get(b' basis functions', r'^\s*(\d+) basis functions', 'first' if j.counterpoise else 'last', int)

    p = s.last(b'Standard orientation:')
    if p < 0:
        p = max(s.last(b'Input orientation:'), s.last(b'Z-Matrix orientation:'))
    for p in [q for q, _ in s.all(b'Standard orientation:', b'Input orientation:')] if j.counterpoise else [p] * (p >= 0):
        atoms = gaussian_table(s, p)
        if len(atoms) >= len(j.atoms):
            j.atoms, j.atoms_line = atoms, t.lineno(p)
    j.start = gaussian_table(s, min(q for q in (s.first(b'Standard orientation:'), s.first(b'Input orientation:'), p) if q >= 0)) if j.opt and j.atoms else []
    if not j.atoms and before:
        j.atoms, j.atoms_line = before.atoms, before.atoms_line

    basis = pairs[0][1] if pairs else ''
    if basis.startswith('gen') or s.first(b'General basis read from cards') >= 0:
        j.basis_by = gaussian_gen(s, j)
        j.basis = basis_text(j.basis_by) or 'general basis'
    else:
        std = s.get(b'Standard basis:', r'Standard basis:\s+(\S+)', kind=str)
        j.basis = basis_name(basis or std or (before.basis if before else ''))
    if before and j.basis.lower() in ('chkbas', ''):
        j.basis, j.basis_by = before.basis, before.basis_by
    if layers:
        j.basis, j.basis_by = '', []

    p = s.last(b'Solvent              :')
    if p >= 0:
        line = t.line(p)
        eps = re.search(r'Eps=\s*([\d.]+)', line) or re.search(r'Eps\s+=\s*([\d.]+)', next(s.rows(p))[1])
        model = 'SMD' if b'SMD-Coulomb' in s else (s.get(b'Model                :', r':\s*([\w-]+)', kind=str) or 'PCM')
        name = re.search(r':\s*([^,]+)', line).group(1).strip().lower()
        eps = float(eps.group(1)) if eps else None
        if 'generic' in low and name == 'water' and eps and abs(eps - 78.3553) > .01:
            name = ''                                  # solvent=generic keeps the name "water" and changes epsilon
        j.solvent = Solvent({'PCM': 'IEFPCM', 'C-PCM': 'CPCM'}.get(model, model), name, eps)
        j.solvent_src = t.src(p)

    energy = gaussian_energies(s, j, label, low)
    j.E = energy[-1] if energy else None
    j.steps = energy if j.opt else []

    for a, word in (('ZPE', b'Zero-point correction='), ('dH', b'Thermal correction to Enthalpy='),
                    ('dG', b'Thermal correction to Gibbs Free Energy='), ('E0', b'Sum of electronic and zero-point Energies='),
                    ('H', b'Sum of electronic and thermal Enthalpies='), ('G', b'Sum of electronic and thermal Free Energies=')):
        if getattr(j, a) is None:
            setattr(j, a, s.get(word, r'=\s*(-?[\d.]+)'))
    j.T = s.get(b' Temperature ', r'Temperature\s+([\d.]+) Kelvin')
    j.P = s.get(b' Temperature ', r'Pressure\s+([\d.]+) Atm')
    p = s.last(b'E (Thermal)')
    if p >= 0:
        for q, row in s.rows(p):
            if row.startswith(' Total'):
                j.S = t.num(q, row.split()[-1])
                break
    start = s.last(b'Harmonic frequencies')                       # they come more than once with calcall and hpmodes
    for p, w in s.all(b' Frequencies -- ', b' IR Inten    -- '):
        if p > start:
            (j.freqs if w == b' Frequencies -- ' else j.ir).extend(t.num(p, x) for x in REAL.findall(t.line(p).split('--')[1]))
    if j.opt:                                      # "opt freq" runs as two steps, and force constants of the first geometry (calcfc) are not those of the last
        j.freq = max(s.last(b' Frequencies -- '), s.last(b' Zero-point correction=')) > s.last(b'SCF Done:')      # an atom has no frequencies
        if not j.freq:
            j.freqs, j.ir = [], []
            j.ZPE = j.dH = j.dG = j.E0 = j.H = j.G = j.T = j.P = j.S = None

    occ, virt = [], []
    for spin in (b'Alpha', b' Beta') * (not j.counterpoise):
        p = s.last(b' ' + spin + b'  occ. eigenvalues --')
        q = s.first(b' ' + spin + b' virt. eigenvalues --', p) if p >= 0 else -1
        if p >= 0 and q >= 0:
            a, z = (re.findall(r'-?\d*\.\d+', t.line(x).split('--', 1)[1]) for x in (p, q))      # some builds leave out the zero before the point
            if a and z:
                occ.append(t.num(p, a[-1]))
                virt.append(t.num(q, z[0]))
    if occ:
        j.homo, j.lumo = max(occ), min(virt)
    j.s2 = s.get(b'S**2 before annihilation', r'annihilation\s+([\d.]+)')

    p = s.first(b'ModRedundant input section has been read')
    if p >= 0:
        for _, row in s.rows(p):
            c = row.split()
            if not c or c[0] not in 'XBADLO':
                break
            j.frozen += c[0] == 'X' and c[-1] == 'F'
            if j.opt and 'S' in c[2:]:
                j.special = 'scan'
    j.converged = b'Optimization completed' in s if j.opt else None
    j.done = b'Normal termination of Gaussian' in s
    p = s.first(b'Error termination')
    if p >= 0 and not j.done:
        j.error = t.src(p)


def gaussian_table(s, p):
    """The atoms of one table of coordinates, without ghosts and dummies."""
    atoms = []
    for _, row in s.rows(p, 4):
        c = row.split()
        if len(c) not in (5, 6) or not c[0].isdigit():         # there is not always a column with the atomic type
            break
        if int(c[1]) > 0:
            atoms.append((ELEMENTS[int(c[1])],) + tuple(float(x) for x in c[-3:]))
    return atoms


def composite(jobs, parts):
    """The jobs that a recipe like CBS-QB3 runs one after the other, made into the one that was asked for."""
    j, end = copy.copy(jobs[0]), parts[-1]
    j.atoms, j.atoms_line = next(((x.atoms, x.atoms_line) for x in reversed(jobs) if x.atoms), ([], None))
    freq = next((x for x in jobs if x.freqs), j)
    j.freqs, j.ir, j.opt, j.freq = freq.freqs, freq.ir, True, True
    j.basis, j.basis_by, j.homo, j.lumo, j.steps = '', [], None, None, []
    j.converged, j.error = any(b'Optimization completed' in x for x in parts), next((x.error for x in jobs if x.error), None)
    p = end.last(b'(0 K)=')
    m = re.match(r'\s*(\S+?)\s*\(0 K\)=\s*(-?[\d.]+)', end.t.line(p)) if p >= 0 else None
    j.done = bool(m) and all(x.done for x in jobs)
    if m:
        def get(word):
            return end.get(word.encode(), re.escape(word) + r'\s*(-?[\d.]+)')
        j.E0, j.H, j.G, j.ZPE = end.t.num(p, m.group(2)), get(m.group(1) + ' Enthalpy='), get(m.group(1) + ' Free Energy='), get('E(ZPE)=')
        j.T, j.P, j.dH, j.dG, j.S = get('Temperature=') or freq.T, get('Pressure=') or freq.P, None, None, None
        j.E = Num(j.E0 - (j.ZPE or 0.), how='E(0 K) − ZPE', parts=(j.E0, j.ZPE)) if j.ZPE is not None else j.E0
    return j.finish()


def basis_text(rows):
    """'6-31G(d)/LANL2DZ(Pd)' from [(basis, [elements])], the most common one first."""
    return '/'.join('%s(%s)' % (n, ','.join(e)) if k else n for k, (n, e) in enumerate(rows))


def gaussian_gen(s, j):
    """Basis sets given atom by atom, sorted into elements: [('6-31G(d,p)', ['C', 'H']), ('LANL2DZ', ['Mn'])]"""
    out, centers = [], []
    p = s.first(b'General basis read from cards')
    for _, row in s.rows(p) if p >= 0 else ():
        c = row.split()
        if c and c[0] == 'Centers:':
            centers += [int(x) for x in c[1:] if x.isdigit()]
        elif c and c[0] == '****':
            centers = []
        elif len(c) == 1 and centers and re.search('[A-Za-z]', c[0]):
            el = sorted({j.atoms[k - 1][0] for k in centers if k <= len(j.atoms)})
            name = basis_name(c[0])
            for n, e in out:
                if n == name:
                    e += [x for x in el if x not in e]
                    break
            else:
                out.append((name, el))
        elif not c or row.startswith(' ==='):
            break
    return sorted(out, key=lambda x: -len(x[1]))


# ---------------------------------------------------------------- ORCA

def read_orca(t):
    whole = Part(t)
    cuts = [p for p, _ in whole.all(b'JOB NUMBER') if re.search(rb'\$+\s+JOB NUMBER\s+\d+', t.b[max(0, p - 60):p + 20])] or \
        [p for p, _ in whole.all(b'COMPOUND JOB ') if re.match(rb'COMPOUND JOB\s+\d', t.b[p:p + 20])] or [0]
    v = re.search(rb'Program Version\s+(\d[\d.]*\d)', t.b[:400000])
    rows = [(p + 1, re.sub(r'^\|\s*\d+>\s?', '', t.line(p + 1))) for p, _ in whole.all(b'\n|') if re.match(rb'\n\|\s*\d+>', t.b[p:p + 9])]
    decks = [[]]                                                 # the inputs of all jobs stand together at the top, those of a compound job each at its own
    for p, row in rows:
        if re.match(r'(?i)\s*\$new_?job', row):
            decks.append([])
        else:
            decks[-1].append((p, row))
    named = [whole.t.line(p).split(':', 1)[1] for p, _ in whole.all(b'utilizes the basis:')]
    jobs = []
    for i, lo in enumerate(cuts):
        s = Part(t, lo, cuts[i + 1] if i + 1 < len(cuts) else None)
        j = Job(t, 'ORCA')
        j.version, j.n = v.group(1).decode() if v else '', i + 1
        basis = s.get(b'utilizes the basis:', r'basis:\s*(.+)', 'first', str) or (named[i] if len(named) == len(cuts) else named[0] if len(set(named)) == 1 else '')
        orca_job(s, j, [x for x in rows if lo and lo < x[0] < s.hi] or decks[min(i, len(decks) - 1)], basis, whole)
        jobs += at_temperatures(s, j, [p for p, _ in s.all(b'THERMOCHEMISTRY AT') if p > s.last(b'VIBRATIONAL FREQUENCIES')], orca_heat)
    return jobs


def at_temperatures(s, j, starts, read):
    """The job once for every temperature it was asked to work out energies at. starts: where the blocks begin that read takes the numbers from."""
    out = {}
    for a, z in zip(starts or [s.lo], (starts or [s.lo])[1:] + [s.hi]):
        x = copy.copy(j)
        read(Part(s.t, a, z), x)
        out[x.T, x.P] = x.finish()
    return list(out.values())


# words in the first line of an ORCA input that do not name a method
ORCA_OPTION = re.compile(r'''(?ix)
    (allow)?(r|u|ro)(hf|ks) | sp | energy | (num)?(engrad|grad) | (an|num)?freq | \w*opt(ts|h)? | \w*(scan|neb|goat|irc|docker|solvator)\S* | md | qm/\S+ | cim |
    \w*(scf|conv|diis|trah|pno|grid|pop|print|start|guess|core|fc|sym|shift|iter|disp|rel|damp)\w* | (no)?(ri|cosx|rijcosx|rijonx|rijk|ri-?jk|rijdx|abc|nl|scnl|vv10|gcp|led|nbo|npa) |
    grid\w* | defgrid\d | pal\d+ | \w*direct | d2 | d3\w* | d4 | gcp\(\S+\) |
    (cpcmc?|c-?pcm|smd|cosmo\S*|alpb|gbsa|ddcosmo|cpcmx)(\(.*\))? | .*/(c|j|jk|cx|cabs)(-?f12)? | autoaux | \S*cabs |
    (ma-|zora-|dkh-|x2c-|sarc\S*-?|heavy-|saug-|aug-|jul-|jun-|may-)*(def2?|cc|sto|pc|pcseg|ano|epr|iglo|lanl|cep|sarc|x2c)-?\S+ | \d-\d+\+*g\S* | (dz|tz|qz|sv|v[dtq]z|tzv|qzv)\S* |
    sdd\w* | lanl\w* | mini\w? | midi\w* | zora | dkh\d? | x2c | \w*(file|keep\w+) | angs | bohrs | nmr | epr | extrapolate\S* | decontract\w* | uno | uco | flipspin | \d+
''')
# those that name the basis of the orbitals
ORCA_BASIS = re.compile(r'''(?ix) (?!.*(/|cabs$))
    ((ma-|zora-|dkh-|heavy-|saug-|d-aug-|t?aug-|jul-|jun-|may-)*(def2?-\S+ | cc-p\S+ | pc(seg|j|x)?-\d\S* | ano-\S+ | \d-\d+\+*g\S* | sv | svp | sv\(p\) | tzv | tzvp+ | tzv\(\S+\) | qzvp+) |
     sto-\dg\S* | epr-i+ | iglo-i+ | lanl\S+ | cep-\S+ | sarc2?-\S+ | x2c-\S+ | dz | dzp | tz2p\S* | v[dtq]zp? | minix?s? | midi\S* | sdd(all)?)
''')


def orca_job(s, j, rows, basis, whole):
    t = s.t
    deck = '\n'.join(row for _, row in rows)
    calls = [(p, row.split('#')[0].strip()) for p, row in rows if row.strip().startswith('!')]
    j.route = ' '.join(row for _, row in calls)
    j.route_src = j.level_src = t.src(calls[0][0]) if calls else None
    words = j.route.replace('!', ' ').split()
    low = [w.lower() for w in words]
    named = re.findall(r'(?im)\bfunctional\s+([\w/()-]+)', deck) + re.findall(r'(?i)%\s*(casscf)\b', deck) + re.findall(r'(?i)\bptmethod\s+(\w+)', deck)
    for w in words + [x.replace('_', '-') for x in named]:
        k, _ = method_key(split_dispersion(w)[0])
        if k and not (k in ('hf', 'scf') and j.key):
            j.set_method(w)
        if w.lower() in DISPERSION:
            j.disp = DISPERSION[w.lower()]
    if not j.key:                                                # not a method of the table: the one word that nothing else explains, or what the output says
        rest = [w for w in dict.fromkeys(words) if not ORCA_OPTION.fullmatch(w)]
        parts = [(s.get(word, r'\.{3,}\s+(.+)', kind=str) or '').strip() for word in (b'Exchange Functional    Exchange', b'Correlation Functional Correlation')]
        if b'DFT(GTOs)' in s:
            j.name = rest[0] if len(rest) == 1 else 'DFT (%s exchange, %s correlation)' % tuple(x or 'no' for x in parts)
        elif rest and any(w in s for w in (b'ORCA MP2', b'ORCA-MATRIX DRIVEN CI', b'ORCA-CASSCF', b'ORCA-AUTOCI', b'M R C I')):
            j.name = rest[0] if len(rest) == 1 else 'correlated method (%s)' % ' '.join(rest)
        else:
            j.set_method('HF')
    if j.disp in ('D3', 'D3(BJ)'):                                # the word D3 alone means one or the other, depending on the version
        j.disp = next((name for x, word, name in ((s, b'USING zero damping', 'D3'), (s, b'USING Becke-Johnson damping', 'D3(BJ)'), (whole, b'zero-damping scheme', 'D3'),
                                                  (whole, b'Becke-Johnson damping scheme', 'D3(BJ)')) if word in x), j.disp)
    j.spin = 'u' if s.get(b'Hartree-Fock type      HFTyp', r'\.\s+(\w+)', kind=str) in ('UHF', 'UKS') else ''
    j.opt = any(re.fullmatch(r'(loose|normal|tight|verytight|sloppy|crude|c|z|l-|)opt(ts|h)?', w) for w in low) or \
        b'ORCA OPTIMIZATION COORDINATE SETUP' in s
    j.ts = 'optts' in low or bool(re.search(r'(?i)ts_search\s+ef', deck))
    j.freq = b'VIBRATIONAL FREQUENCIES' in s
    j.special = next((n for w, n in (('irc', 'IRC path'), ('neb', 'NEB path'), ('goat', 'conformer search'), ('md', 'dynamics'))
                      if any(x == w or x.startswith(w + '-') for x in low)), '')
    if re.search(r'(?im)^\s*%?\s*(geom\s+)?scan\b', deck) or b'* Parameter Scan Calculation *' in s:
        j.special = 'scan'
    if re.search(r'(?im)^\s*%\s*(tddft|cis)\b', deck):
        j.special = 'excited-state job' if j.key == 'hf' else 'TD-DFT job'

    asked = {w.lower(): w for w in words if ORCA_BASIS.fullmatch(w)}
    limit = re.search(r'(?i)\bextrapolate\w*\(([^)]*)\)', j.route)
    ends = [t.line(p).split('=')[1].strip() for p, _ in s.all(b'Extrapolated Energy ') if '=' in t.line(p)]
    if limit:
        j.basis = 'CBS(%s)' % ('/'.join(basis_name(x) for x in ends) if len(ends) > 1 else limit.group(1).replace(' ', ''))
    else:                                                        # old versions print 6-31G for 6-31G*, so the word in the input counts
        j.basis = basis_name(list(asked.values())[0] if len(asked) == 1 else basis.strip().rstrip(','))
    j.nbf = s.get(b' Basis Dimension ', r'\.\s+(\d+)', kind=int) or s.get(b'Number of basis functions', r'\.\.\.\s+(\d+)', kind=int)       # the second may be that before contraction
    j.charge = s.get(b' Total Charge ', r'\.\s+(-?\d+)', kind=int)
    j.mult = s.get(b' Multiplicity           Mult', r'\.\s+(\d+)', kind=int)
    p = s.first(b' Total Charge ')
    j.charge_src = t.src(p) if p >= 0 else None
    if j.charge is None or j.mult is None:                       # short outputs do not repeat what the input says
        for p, row in rows:
            m = re.match(r'(?i)\s*\*\s*(?:xyz|xyzfile|int|internal|gzmt|gzmtfile)\s+(-?\d+)\s+(\d+)', row)
            if m:
                j.charge, j.mult, j.charge_src = int(m.group(1)), int(m.group(2)), t.src(p)
            for a, value in re.findall(r'(?i)\b(charge|mult)\s+(-?\d+)', row) if re.search(r'(?i)%\s*coords\b', deck) else ():
                setattr(j, a.lower(), int(value))
                j.charge_src = t.src(p) if a.lower() == 'charge' else j.charge_src
    for p in dict.fromkeys((s.first(b'CARTESIAN COORDINATES (ANGSTROEM)'), s.last(b'CARTESIAN COORDINATES (ANGSTROEM)'))):
        j.start, j.atoms = j.atoms, []
        for _, row in s.rows(p, 1) if p >= 0 else ():
            c = row.split()
            if len(c) < 4:
                break
            if c[0].rstrip('>:') == c[0] and c[0] not in ('-', 'DA', 'Q') and c[1] != ':':      # not a dummy, a ghost, a charge or the potential of an embedding
                j.atoms.append((c[0],) + tuple(float(x) for x in c[-3:]))
        j.atoms_line = t.lineno(p) if p >= 0 else None
    by = {}
    for el, name in re.findall(r'(?im)\bnewgto\s+(\w+)\s+"([^"]+)"', deck) + re.findall(r'(?im)^\s*([a-z]{1,2})\b[^"\n]*\bnewgto\s+"([^"]+)"', deck):
        el = ELEMENTS[int(el)] if el.isdigit() and int(el) < len(ELEMENTS) else el.capitalize()
        if el in {a[0] for a in j.atoms} and el not in by.setdefault(basis_name(name), []):
            by[basis_name(name)].append(el)
    if any(by.values()) and not limit:
        rest = sorted({a[0] for a in j.atoms} - set(sum(by.values(), [])))
        j.basis_by = [(j.basis, rest)] * bool(rest) + sorted((x for x in by.items() if x[1]), key=lambda x: -len(x[1]))
        j.basis = basis_text(j.basis_by)

    smd, pcm = b'SMD-CDS' in s or b'utilizes the SMD' in whole and re.search(r'(?i)\bsmd', deck), s.first(b'CPCM SOLVATION MODEL')
    if smd or pcm >= 0:
        name = (s.get(b'Solvent:  ', r'\.\.\.\s*(.+)', kind=str) or '').strip().lower()
        eps = s.get(b'  Epsilon   ', r'\.\.\.\s+([\d.]+)')
        j.solvent = Solvent('SMD' if smd else 'CPCM', name, float(eps) if eps else None)
        j.solvent_src = eps.src if eps else None

    roots = re.findall(r'(?im)^\s*nroots\s+([\d, ]+)', deck)
    if any(sum(int(x) for x in re.findall(r'\d+', r)) > 1 for r in roots) and not j.special:
        j.special = 'several electronic states'
    vib = s.last(b'VIBRATIONAL FREQUENCIES')
    e = [p for p, _ in s.all(b'FINAL SINGLE POINT ENERGY')]
    good = [p for p in e if vib < 0 or p < vib] or e
    if good:
        j.E = s.t.num(good[-1], REAL.search(t.line(good[-1])).group())
        j.steps = [t.num(p, REAL.search(t.line(p)).group()) for p in good] if j.opt else []
        if 'not fully converged' in t.line(good[-1]):
            j.error = t.src(good[-1])
    if vib >= 0:
        modes = {}
        for p, row in s.rows(vib, 1):
            m = re.match(r'\s*(\d+):\s+(-?[\d.]+)\s+cm\*\*-1', row)
            if m and abs(float(m.group(2))) > 1e-6:
                modes[int(m.group(1))] = t.num(p, m.group(2))
            elif modes and not row.strip():
                break
        inten, col, p = {}, 0, s.last(b'IR SPECTRUM')
        for _, row in s.rows(p, 1) if p >= 0 else ():
            if 'Mode' in row and ' Int ' in row:           # version 4 has the km/mol column first, later ones second
                col = 1
            m = re.match(r'\s*(\d+):\s+-?[\d.]+\s+([^(]+)', row)
            if m:
                inten[int(m.group(1))] = float(m.group(2).split()[col])
            elif inten:
                break
        j.freqs = list(modes.values())
        j.ir = [inten.get(k, 0.) for k in modes] if inten else []
    j.qrrho = b'QRRHO' in s

    p = s.last(b'ORBITAL ENERGIES')
    occ, virt = [], []
    for q, row in s.rows(p, 1) if p >= 0 else ():
        c = row.split()
        if len(c) >= 4 and c[0].isdigit() and REAL.fullmatch(c[1]):
            (occ if float(c[1]) > .5 else virt).append((float(c[2]), q, c[2]))
        elif row.startswith(('---', '***', '  *')) and occ:
            break
    if occ and virt:
        j.homo, j.lumo = (t.num(q, x) for _, q, x in (max(occ), min(virt)))
    j.s2 = s.get(b'Expectation value of <S**2>', r':\s+([\d.]+)')

    j.converged = b'THE OPTIMIZATION HAS CONVERGED' in s if j.opt else None
    j.done = b'ORCA TERMINATED NORMALLY' in whole
    if not j.done:
        for w in (b'ORCA finished by error termination', b'error termination in', b'aborting the run', b'UNRECOGNIZED OR DUPLICATED'):
            p = whole.first(w)
            if p >= 0:
                j.error = t.src(p)
                break


def orca_heat(s, j):
    for a, word in (('T', b'Temperature         ...'), ('P', b'Pressure            ...'), ('ZPE', b'Zero point energy                ...'),
                    ('H', b'Total Enthalpy                    ...'), ('G', b'Final Gibbs free energy         ...')):
        setattr(j, a, s.get(word, r'\.\.\.\s+(-?[\d.]+)'))
    ts = s.get(b'Final entropy term                ...', r'\.\.\.\s+(-?[\d.]+)')
    if ts is not None and j.T:
        j.S = Num(ts * EH_KCAL * 1000 / j.T, how='T·S / T', parts=(ts, j.T))


# ---------------------------------------------------------------- NWChem

def read_nwchem(t):
    whole = Part(t)
    v = re.search(rb'\(NWChem\)\s+([\d.]+)', t.b[:400000])
    a = whole.first(b'echo of input deck')
    z = whole.first(b'\n =====', a) if a >= 0 else -1
    z = whole.first(b'\n=====', a) if z < 0 else z
    deck = t.b[a:z].decode('utf-8', 'replace') if 0 <= a < z else ''
    tasks = [(m.group(1).lower().split(), m.start()) for m in re.finditer(r'(?im)^\s*task[ \t]+(.+)$', deck)]
    cuts = [p for p, _ in whole.all(b'NWChem Input Module')] or [0]
    jobs = []
    for i, lo in enumerate(cuts):
        s = Part(t, lo, cuts[i + 1] if i + 1 < len(cuts) else None)
        task = tasks[i][0] if i < len(tasks) else []
        if not task and not any(w in s for w in (b'Total DFT energy', b'Total SCF energy')):
            continue
        j = Job(t, 'NWChem')
        j.version, j.n = v.group(1).decode() if v else '', jobs[-1].n + 1 if jobs else 1
        shape = [m.group(1).strip('"') for m in re.finditer(r'(?im)^\s*set[ \t]+geometry[ \t]+(\S+)', deck[:tasks[i][1]] if i < len(tasks) else '')]
        nwchem_job(s, j, task, deck, jobs[-1] if jobs else None, whole, shape[-1] if shape else '')
        jobs += at_temperatures(s, j, [p for p, _ in s.all(b'Temperature                      =')], nwchem_heat) if j.freq else [j.finish()]
    return jobs


def nwchem_job(s, j, task, deck, before, whole, shape=''):
    t = s.t
    j.route = 'task ' + ' '.join(task)
    p = whole.first(b'task ')
    j.route_src = t.src(p) if p >= 0 else None
    j.opt = any(w.startswith(('opt', 'saddle')) for w in task) or b'NWChem Geometry Optimization' in s
    j.ts = 'saddle' in task
    j.freq = b'Projected Infra Red Intensities' in s
    j.special = next((n for w, n in (('neb', 'NEB path'), ('string', 'string path'), ('dynamics', 'dynamics')) if w in task), '')
    if before:
        for a in ('key', 'name', 'disp', 'spin', 'basis', 'basis_by', 'nbf', 'charge', 'mult', 'charge_src', 'solvent',
                  'solvent_src', 'atoms', 'atoms_line', 'level_src'):
            setattr(j, a, getattr(before, a))

    p = s.last(b'XC Information')
    if p >= 0:
        j.level_src, parts = t.src(p), []
        for q, row in s.rows(p, 1):
            if not row.strip():
                if parts:
                    break
                continue
            parts.append(row.strip())
            if 'Method XC' in row:
                j.level_src = t.src(q)
                break
        text = ' '.join(parts)
        if 'Method XC' in text:
            j.set_method(text.split(' Method XC')[0])
        else:
            pair = [n for n, a, b in (('BP86', 'Becke 1988', 'Perdew 1986'), ('BLYP', 'Becke 1988', 'Lee-Yang-Parr'),
                                      ('PBE', 'PerdewBurkeErnzerhof Exchange', 'PerdewBurkeErnz'), ('SVWN', 'Slater Exchange', 'VWN V Correlation')) if a in text and b in text]
            xc = re.search(r'(?im)^\s*xc[ \t]+(.+)$', deck)
            exact = re.fullmatch(r'Hartree-Fock \(Exact\) Exchange\s+1\.0+', text)
            j.set_method('HF' if exact else pair[0] if pair else xc.group(1).strip() if xc else 'DFT')
    elif s.first(b'Total SCF energy') >= 0:
        j.set_method('HF')
    p = s.last(b'      Dispersion Parameters')
    if p >= 0:
        m = re.search(r'DFT-D(\d)(M?)(BJ)?', ' '.join(row for (_, row), _ in zip(s.rows(p), range(8))))
        j.disp = 'D%s%s%s' % (m.group(1), m.group(2), '(BJ)' if m.group(3) else '') if m else 'D2'

    p = s.last(b'Summary of "ao basis"')
    rows = []
    for _, row in s.rows(p, 3) if p >= 0 else ():
        m = re.match(r'\s*(\S+)\s+(\S.*?)\s{2,}(?:\d+\s+\d+\s|on all atoms)', row)
        if not m:
            if rows:
                break
            continue
        if not re.match(r'(?i)bq|x(?!e)', m.group(1)):           # the functions of a ghost
            rows.append((m.group(1), basis_name(m.group(2))))
    if rows:
        by = {}
        for tag, name in rows:
            by.setdefault(name, []).append(re.sub(r'[^A-Za-z].*', '', tag).capitalize())
        j.basis_by = sorted(by.items(), key=lambda x: -len(x[1])) if len(by) > 1 else []
        j.basis = basis_text(j.basis_by) or rows[0][1]
    j.nbf = s.get(b'AO basis - number of functions:', r':\s+(\d+)', kind=int) or \
        s.get(b' functions       =', r'=\s+(\d+)', kind=int) or j.nbf
    p = s.first(b'Charge           :')
    if p >= 0:
        j.charge, j.charge_src = int(t.line(p).split(':')[1]), t.src(p)
        j.mult = s.get(b'Spin multiplicity:', r':\s+(\d+)', kind=int)
        if s.get(b'Wavefunction type:', r':\s+(.+)', kind=str) == 'spin polarized.':
            j.spin = 'u'
    elif s.last(b' charge          =') >= 0:
        j.charge = int(s.get(b' charge          =', r'=\s+(-?[\d.]+)') or 0)
        alone, more, less = (s.get(w, r'=\s+(\d+)', kind=int) for w in (b'  open shells     =', b'  alpha electrons =', b'  beta  electrons ='))
        j.mult = (alone if alone is not None else (more or 0) - (less or 0)) + 1
    shapes = [p for p, _ in s.all(b'Output coordinates in ')]
    if shape and any(b'Geometry "%s"' % shape.encode() in t.b[max(0, p - 300):p] for p in shapes):
        shapes = [p for p in shapes if b'Geometry "%s"' % shape.encode() in t.b[max(0, p - 300):p]]
    elif shape and not shapes:                                    # printed with all the others, before an earlier task
        shapes = [p for p, _ in whole.all(b'Output coordinates in ') if p < s.lo and b'Geometry "%s"' % shape.encode() in t.b[max(0, p - 300):p]][-1:]
    for p in sorted(set(shapes[:1] + shapes[-1:])):
        j.start, j.atoms, j.atoms_line = j.atoms, [], t.lineno(p)
        unit = re.search(r'in (\S+) \(scale by\s+([\d.]+)', t.line(p))
        f = float(unit.group(2)) * BOHR if unit and unit.group(1) != 'angstroms' else 1.
        for _, row in s.rows(p, 3):
            c = row.split()
            if len(c) != 6 or not c[0].isdigit():
                break
            if float(c[2]) > .5:                                  # not a ghost
                j.atoms.append((ELEMENTS[int(round(float(c[2])))],) + tuple(float(x) * f for x in c[3:]))
    if b'COSMO' in s and re.search(r'(?im)^\s*cosmo\b', deck):
        eps = s.get(b'dielectric constant', r'=\s+([\d.]+)')
        smd = bool(re.search(r'(?i)do_cosmo_smd\s+(t|\.t)', deck))
        name = re.search(r'(?im)^\s*solvent[ \t]+(\S+)', deck)
        name = s.get(b' solvname_long:', r':\s+(.*\S)', kind=str) or (name.group(1) if name else '')
        if name == 'unknown' or name == 'water' and eps and abs(eps - 78.4) > .5:
            name = ''                                            # only the dielectric constant was given
        j.solvent = Solvent('SMD' if smd else 'COSMO', name.lower(), float(eps) if eps else None)
        j.solvent_src = eps.src if eps else None

    kinds = ((b'CCSD(T) total energy / hartree', 'CCSD(T)'), (b'Total CCSD(T) energy:', 'CCSD(T)'), (b'Total MP2 energy', 'MP2'),
             (b'Total DFT energy', ''), (b'Total SCF energy', ''))
    for word, name in kinds:
        e = [p for p, _ in s.all(word)]
        if e:
            if name:
                j.set_method(name)
            p = e[-1] if j.opt else e[0]               # a numerical Hessian goes on to displaced geometries
            j.E = t.num(p, REAL.search(t.line(p)[t.line(p).index('energy'):]).group())
            break
    if j.opt:
        steps = {}
        for p, _ in s.all(b'\n@ '):
            c = t.line(p + 1).split()
            if len(c) > 3 and c[1].isdigit():
                steps[int(c[1])] = t.num(p + 1, c[2])
        j.steps = [steps[k] for k in sorted(steps)]
    if j.freq:
        p = s.last(b'Projected Infra Red Intensities')
        for q, row in s.rows(p, 2):
            m = re.match(r'\s*\d+\s+(-?[\d.]+)\s+\|\|\s+(.+)', row)
            if not m:
                break
            if abs(float(m.group(1))) > .05:            # translations and rotations are projected out to zero
                j.freqs.append(t.num(q, m.group(1)))
                j.ir.append(float(m.group(2).split()[2]))
    p = s.last(b'Final Molecular Orbital Analysis')
    if s.last(b'Final Alpha Molecular Orbital Analysis') > p:
        p = s.last(b'Final Alpha Molecular Orbital Analysis')
    occ, virt = [], []
    for q, _ in Part(t, p, s.hi).all(b' Vector ') if p >= 0 else ():
        m = re.search(r'Occ=(\S+)\s+E=\s*(-?[\d.]+D[-+]\d+)', t.line(q))
        if m:
            (occ if real(m.group(1)) > .5 else virt).append((real(m.group(2)), q, m.group(2)))
    if occ and virt:
        j.homo, j.lumo = (t.num(q, x) for _, q, x in (max(occ), min(virt)))
    j.s2 = s.get(b'<S2> =', r'<S2> =\s+([\d.]+)')

    j.converged = b'Optimization converged' in s if j.opt else None
    j.done = b'Task  times  cpu' in s
    if not j.done:
        for w in (b'This type of error', b'Received an Error', b'There is an error', b'0:Terminate'):
            p = s.first(w)
            if p >= 0:
                j.error = t.src(p)
                break


def nwchem_heat(s, j):
    au = r'\(\s*(-?[\d.]+) au\)'
    j.ZPE, j.dH = s.get(b'Zero-Point correction to Energy', au), s.get(b'Thermal correction to Enthalpy', au)
    j.S = s.get(b'Total Entropy  ', r'=\s+([\d.]+)')
    j.T = s.get(b'Temperature                      =', r'=\s+([\d.]+)K')
    j.P = Num(1.)


# ---------------------------------------------------------------- Psi4

def elsewhere(j, old, new):
    """Whether an SCF of Psi4 is on another structure than the one before. Finite differences and the steps of an optimisation are not."""
    if not old or not new:
        return False
    if [a[0] for a in old[0]] != [a[0] for a in new[0]] or old[2:4] != new[2:4]:
        return True
    return bool(new[0]) and not (j.opt and not j.converged) and rmsd(old[0], new[0]) > .05


def read_psi4(t):
    whole = Part(t)
    v = re.search(rb'Psi4 (\S+) release', t.b[:400000]) or re.search(rb'Psi4 (\S+)', t.b[:400000])
    jobs, j, func, func_src, basis, nbf, fresh, geom, orb, s2 = [], None, '', None, '', None, False, None, {}, None
    scf = []                                               # every SCF: finite differences visit many geometries
    words = whole.all(b' Composite Functional', b'==> Primary Basis <==', b'  Basis Set: ', b'-AO BASIS SET INFORMATION:', b'Number of basis function', b'Geometry (in ', b'Final Energy:',
                      b'    Total Energy =', b'Total Energy              =', b'* CCSD(T) total energy', b'* CCSD total energy',
                      b'Final optimized geometry', b'Optimization is complete', b'OPTKING', b'Total E0, ', b'Correction ZPE',
                      b'Total H, ', b'Total G, ', b'  Total S  ', b'Freq [cm^-1]', b'IR activ [', b'Harmonic Frequency', b'Doubly Occupied:',
                      b'Alpha Occupied:', b'Beta Occupied:', b'Virtual:', b'@S^2 Observed:', b'P = ')
    done_opt, taken, main = False, True, False

    def new():
        j = Job(t, 'Psi4')
        j.version, j.n = v.group(1).decode().rstrip('.') if v else '', len(jobs) + 1
        jobs.append(j)
        return j

    for p, w in words:
        line = t.line(p)
        if w == b' Composite Functional':                         # "=> Composite Functional: B3LYP <=", before 1.1 "=> B3LYP Composite Functional <="
            m = re.search(r'=> (?:Composite Functional: )?(.+?)(?: Composite Functional)? <=', line)
            func, func_src = m.group(1).strip() if m else func, t.src(p)
        elif w == b'==> Primary Basis <==':
            main = True
        elif w == b'  Basis Set: ':                               # those for density fitting have the same heading
            if main:
                basis, fresh, main = basis_name(line.split(':', 1)[1].strip()), True, False
        elif w == b'-AO BASIS SET INFORMATION:':                  # version 0.5
            if main:
                facts = dict(re.findall(r'(?m)^ +(\S.*?) *= *(.*)$', '\n'.join(row for (_, row), _ in zip(whole.rows(p), range(7)))))
                basis, nbf, main = basis_name(facts.get('Name', '')), int(facts.get('Number of SO') or 0) or None, False
        elif w == b'Number of basis function' and basis and fresh:
            nbf, fresh = int(line.split(':')[1]), False
        elif w == b'Geometry (in ':
            f = BOHR if 'Bohr' in line else 1.
            atoms = []
            found = False
            for _, row in whole.rows(p):
                m = re.match(r'\s*([A-Za-z]+)(\S*)' + r'\s+(-?\d+\.\d+)' * 3, row)
                if m and m.group(2)[:1] != '(' and m.group(1) != 'X':          # Gh(O) is a ghost
                    atoms.append((m.group(1).capitalize(),) + tuple(float(x) * f for x in m.groups()[2:]))
                elif found and not m:
                    break
                found = found or bool(m)
            m = re.search(r'charge = (-?\d+), multiplicity = (\d+)', line)
            geom = (atoms, t.lineno(p), int(m.group(1)) if m else 0, int(m.group(2)) if m else 1, t.src(p))
            if done_opt and not taken:
                j.atoms, j.atoms_line, taken = atoms, geom[1], True
        elif w == b'@S^2 Observed:':
            s2 = t.num(p, REAL.search(line).group())
        elif w in (b'Doubly Occupied:', b'Alpha Occupied:', b'Beta Occupied:', b'Virtual:'):
            for q, row in whole.rows(p, 1):
                e = re.findall(r"\d+\S*\s+(-?\d+\.\d+)", row)
                if not e:
                    break
                orb.setdefault(w == b'Virtual:', []).extend((float(x), q, x) for x in e)
        elif w == b'Final Energy:':
            ks = 'KS' in line
            name, disp = split_dispersion(func if ks else 'HF')
            if j is None or scf and ((scf[-1][5], scf[-1][6]) != (func if ks else 'HF', basis) or elsewhere(j, scf[-1][1], geom)):
                j, done_opt, taken, scf = new(), False, True, []
            if not scf:
                j.set_method(name)
                j.disp, j.basis, j.nbf = disp, basis, nbf
                j.level_src = j.route_src = func_src if ks else t.src(p)
                j.spin = 'u' if '@DF-U' in line or '@U' in line else ''
                j.charge, j.mult, j.charge_src = geom[2:] if geom else (None, None, None)
            scf.append([t.num(p, REAL.search(line.split(':')[1]).group()), geom, orb, s2, None, func if ks else 'HF', basis])
            orb, s2 = {}, None
        elif j is None:
            continue
        elif w == b'    Total Energy =':
            if scf:
                scf[-1][0] = t.num(p, REAL.search(line).group())
        elif w == b'Total Energy              =' and 'SCS' not in line and '[Eh]' in line:
            j.set_method('MP2')
            j.E = t.num(p, REAL.search(line).group())
        elif w in (b'* CCSD(T) total energy', b'* CCSD total energy'):
            j.set_method('CCSD(T)' if b'(T)' in w else 'CCSD')
            j.E = t.num(p, REAL.search(line.split('=')[1]).group())
        elif w == b'OPTKING':
            j.opt = True
            j.converged = bool(j.converged)
        elif w in (b'Final optimized geometry', b'Optimization is complete'):
            j.opt = j.converged = done_opt = True
            taken = False
            j.steps = [x[0] for x in scf]
            j.E = scf[-1][0] if scf else j.E
        elif w == b'Total E0, ':
            j.E = t.num(p, re.search(r'(-\d+\.\d+) \[Eh\]', line).group(1))
        elif w == b'Correction ZPE':
            j.ZPE = t.num(p, re.search(r'(-?[\d.]+) \[Eh\]', line).group(1))
        elif w in (b'Total H, ', b'Total G, '):
            m = re.search(r'at\s+([\d.]+) \[K\]\s+(-?[\d.]+)', line)
            setattr(j, 'H' if w == b'Total H, ' else 'G', t.num(p, m.group(2)))
            j.T = t.num(p, m.group(1))
        elif w == b'  Total S  ':
            j.S = t.num(p, REAL.search(line).group())
        elif w == b'P = ' and 'Translational S' in line:
            j.P = t.num(p, float(re.search(r'P = ([\d.]+) \[Pa\]', line).group(1)) / 101325)
        elif w == b'Freq [cm^-1]':
            j.freq = True
            j.freqs += [t.num(p, (-1 if x[1] else 1) * float(x[0])) for x in re.findall(r'(\d+\.\d+)(i?)', line.split(']')[1])]
        elif w == b'IR activ [':
            j.ir += [float(x) for x in REAL.findall(line.split(']')[1])]
        elif w == b'Harmonic Frequency':                          # the table of version 1.0
            j.freq = True
            for q, row in whole.rows(p, 2):
                m = re.match(r'\s+\S+\s+(\d+\.\d+)(i?)\s*$', row)
                if not m:
                    break
                j.freqs.append(t.num(q, (-1 if m.group(2) else 1) * float(m.group(1))))
        if j is not None and scf and w == b'    Total Energy =' and METHODS.get(j.key, ('', 2))[1] < 3:
            if not (done_opt or b'finite-differ' in Part(t, 0, p)):
                j.E = scf[-1][0]
        if j is not None:
            j._scf = scf
    ended = b' exiting successfully' in whole
    for j in jobs:
        rec = [x for x in j._scf if j.E is not None and abs(x[0] - j.E) < 2e-8] or j._scf[-1:]
        if rec:
            _, g, orb, j.s2 = rec[0][:4]
            if g and not j.atoms:
                j.atoms, j.atoms_line = g[0], g[1]
            if orb.get(False) and orb.get(True):
                j.homo, j.lumo = (t.num(q, x) for _, q, x in (max(orb[False]), min(orb[True])))
        j.opt = bool(j.opt)
        j.steps = j.steps if j.opt else []
        j.done = ended
        if not ended:
            p = whole.first(b'Psi4 encountered an error')
            j.error = t.src(p) if p >= 0 else None
        del j._scf
        j.finish()
    return jobs


# ---------------------------------------------------------------- xTB and QUICK

def xtb_atoms(s, p):
    """The last structure, which xtb writes in the format of its input: xyz, SDF or, in bohr, that of Turbomole."""
    atoms, x = [], r'\s+(-?\d+\.\d+)'
    for (_, row), k in zip(s.rows(p, 1), range(100000)):
        a = re.match(r'\s*([A-Za-z]{1,2})' + x * 3 + r'\s*$', row)
        b = re.match(x * 3 + r'\s+([A-Za-z]{1,2})(\s+\d.*)?$', ' ' + row)
        if a:
            atoms.append((a.group(1).capitalize(),) + tuple(float(v) for v in a.groups()[1:]))
        elif b:
            atoms.append((b.group(4).capitalize(),) + tuple(float(v) * (1. if b.group(5) else BOHR) for v in b.groups()[:3]))
        elif atoms or k > 8:
            break
    return atoms


def read_xtb(t):
    s, j = Part(t), Job(t, 'xTB')
    j.version = s.get(b'xtb version', r'version ([\d.]+)', 'first', str) or ''
    ham = s.get(b'Hamiltonian', r'Hamiltonian\s+(GFN\S+)', kind=str)
    j.set_method(ham or 'GFN-FF')
    p = s.first(b'Hamiltonian                  GFN')
    j.level_src = t.src(p) if p >= 0 else None
    j.route = s.get(b'program call', r':\s*(.+)', 'first', str) or ''
    p = s.first(b'program call')
    j.route_src = t.src(p) if p >= 0 else None
    j.nbf = s.get(b'# basis functions', r'(\d+)\s+:', kind=int)
    j.charge = int(s.get(b'net charge', r'charge\s+(-?\d+)', 'first', int) or 0)
    j.mult = int(s.get(b'unpaired electrons', r'electrons\s+(\d+)', 'first', int) or 0) + 1
    model = s.get(b'* Solvation model:', r'model:\s*(\S+)', kind=str)
    if model:
        name = s.get(b'Solvent  ', r'Solvent\s+(\S+)', kind=str) or ''
        eps = s.get(b'Dielectric constant', r'constant\s+([\d.]+)')
        j.solvent = Solvent(model, name.lower(), float(eps) if eps else None)
    for a, word in (('E', b'| TOTAL ENERGY '), ('H', b'| TOTAL ENTHALPY '), ('G', b'| TOTAL FREE ENERGY '), ('ZPE', b':: zero point energy ')):
        setattr(j, a, s.get(word, r'(-?\d+\.\d+)'))
    j.steps = [t.num(p, REAL.search(t.line(p)).group()) for p, _ in s.all(b'* total energy  :')]
    j.opt = bool(j.steps)
    j.converged = b'GEOMETRY OPTIMIZATION CONVERGED' in s if j.opt else None
    p = s.last(b'   T/K ')
    if p >= 0:
        for q, row in s.rows(p, 1):
            m = re.match(r'\s+(\d+\.\d+)\s', row)
            if m:
                j.T = t.num(q, m.group(1))
                break
    p = s.last(b'vibrational frequencies (cm')
    if p >= 0:
        j.freq, allf = True, []
        for q, row in s.rows(p):
            if not row.startswith('eigval'):
                break
            allf += [t.num(q, x) for x in REAL.findall(row)]
        p = s.last(b'IR intensities (km')
        inten = []
        for _, row in s.rows(p) if p >= 0 else ():
            x = re.findall(r'\d+:\s*([\d.]+)', row)
            if not x:
                break
            inten += [float(y) for y in x]
        keep = [k for k, f in enumerate(allf) if abs(f) > .05]
        j.freqs, j.ir = [allf[k] for k in keep], [inten[k] for k in keep] if len(inten) == len(allf) else []
        j.qrrho = True
    p = s.last(b'final structure:')
    if p >= 0:
        j.atoms, j.atoms_line = xtb_atoms(s, p), t.lineno(p)
    else:
        name = s.get(b'coordinate file', r':\s*(\S+)', 'first', str)
        near = os.path.join(os.path.dirname(t.path), os.path.basename(name or ''))
        if name and name.endswith('.xyz') and os.path.isfile(near):
            with open(near, encoding='utf-8', errors='replace') as f:
                j.atoms = [(c[0].capitalize(),) + tuple(float(x) for x in c[1:4]) for c in map(str.split, f.readlines()[2:]) if len(c) >= 4]
        p = s.first(b'   ID    Z sym.')
        el = []
        for _, row in s.rows(p) if p >= 0 else ():
            m = re.match(r'\s+\d+\s+(\d+)\s+\S+\s+([\d,\- ]+)$', row)
            if not m:
                break
            for span in m.group(2).replace(' ', '').strip(',').split(','):
                a, _, z = span.partition('-')
                el += [ELEMENTS[int(m.group(1))]] * (int(z or a) - int(a) + 1)
        j._formula = hill(el) if el else ''
    for a, word in (('homo', b'(HOMO)'), ('lumo', b'(LUMO)')):
        p = s.last(word)
        if p >= 0:
            setattr(j, a, t.num(p, REAL.findall(t.line(p))[-2]))
    j.done = b'normal termination of xtb' in s or (j.E is not None and b'* finished run on' in s)
    p = s.first(b'abnormal termination')
    j.error = t.src(p) if p >= 0 and not j.done else None
    return [j.finish()]


def read_quick(t):
    s, j = Part(t), Job(t, 'QUICK')
    j.version = s.get(b'QUICK-', r'QUICK-(\d+\.\d+)', 'first', str) or ''
    p = s.first(b'KEYWORD=')
    j.route = t.line(p).split('KEYWORD=', 1)[1].strip() if p >= 0 else ''
    j.route_src = j.level_src = t.src(p) if p >= 0 else None
    words = [w for w in re.split(r'[\s,]+', j.route) if w]
    pairs = dict(w.upper().split('=', 1) for w in words if '=' in w)
    for w in words:
        if method_key(w)[0] and '=' not in w and w.upper() not in ('UHF', 'HF'):
            j.set_method(w)
        if w.lower() in DISPERSION:
            j.disp = DISPERSION[w.lower()]
    if not j.key:
        j.set_method('HF')
    j.spin = 'u' if any(w.upper() in ('UDFT', 'UHF') for w in words) else ''
    j.basis = basis_name(pairs.get('BASIS', ''))
    m = re.search(rb'BASIS INFOS =+\s+BASIS FUNCTIONS =\s*(\d+)', t.b)
    j.nbf = int(m.group(1)) if m else None
    j.charge = s.get(b'TOTAL MOLECULAR CHARGE', r'CHARGE\s+=\s+(-?\d+)', kind=int)
    j.mult = s.get(b'TOTAL MOLECULAR CHARGE', r'MULTIPLICITY\s+=\s+(\d+)', kind=int)
    j.opt = any(w.upper().startswith('OPTIMIZE') for w in words)
    e = [t.num(p, REAL.search(t.line(p)).group()) for p, _ in s.all(b' TOTAL ENERGY         =')]
    j.E = s.get(b'MINIMIZED ENERGY', r'=\s+(-?[\d.]+)') or (e[-1] if e else None)
    j.steps = e if j.opt else []
    j.converged = b'THE GEOMETRY IS NOT OPTIMIZED' not in s if j.opt else None
    p = s.last(b'OPTIMIZED GEOMETRY IN CARTESIAN')
    skip = 1
    if p < 0:
        p, skip = s.first(b'-- INPUT GEOMETRY --'), 0
    if p >= 0:
        j.atoms_line = t.lineno(p)
        for _, row in s.rows(p, skip):
            c = row.split()
            if len(c) != 4:
                break
            j.atoms.append((c[0].capitalize(),) + tuple(float(x) for x in c[1:]))
    j.done = b'Normal Termination' in s
    p = s.first(b'Error Termination')
    j.error = t.src(p) if p >= 0 and not j.done else None
    return [j.finish()]


# ---------------------------------------------------------------- which program wrote the file

READERS = ((b'Entering Gaussian System', read_gaussian), (b' Entering Link 1 = ', read_gaussian),                           # the second one under Windows
           (b'This is part of the Gaussian(R)', read_gaussian), (b'This is the Gaussian(R)', read_gaussian), (b'* O   R   C   A *', read_orca),
           (b'Northwest Computational Chemistry Package', read_nwchem), (b'Psi4: An Open-Source', read_psi4),
           (b'x T B', read_xtb), (b'| BASIS SET PATH:', read_quick))
UNREAD = ((b'Welcome to Q-Chem', 'Q-Chem'), (b'GAMESS VERSION', 'GAMESS'), (b'PROGRAM SYSTEM MOLPRO', 'Molpro'),
          (b'PSI4: An Open-Source', 'Psi4 beta'), (b'TURBOMOLE', 'Turbomole'), (b'Amsterdam Density Functional', 'ADF'), (b'OpenMolcas', 'OpenMolcas'),
          (b'Dalton - An Electronic Structure Program', 'Dalton'), (b'Jaguar version', 'Jaguar'))


class NotQM(Exception):
    """The file is not the output of a quantum chemistry program."""


class Unsupported(Exception):
    """It is, but of a program this version cannot read."""


def reader_for(head):
    if b'generated by the xtb code' in head:              # xtb's g98.out only looks like Gaussian
        raise NotQM
    found = [(head.find(w), r) for w, r in READERS if w in head]
    if found:
        return min(found, key=lambda x: x[0])[1]
    for w, name in UNREAD:
        if w in head:
            raise Unsupported(name)
    raise NotQM


def read_file(path):
    """All jobs in one output file."""
    t = Text(path)
    return reader_for(t.b[:300000])(t)


# ---------------------------------------------------------------- geometry

def eigen(m):
    """Eigenvalues (ascending) and eigenvectors of a small symmetric matrix, by Jacobi rotations."""
    n = len(m)
    a, v = [list(r) for r in m], [[float(i == j) for j in range(n)] for i in range(n)]
    tiny = 1e-15 * (sum(abs(x) for r in a for x in r) + 1e-300)
    for _ in range(200):
        i, j = max(((i, j) for i in range(n) for j in range(i)), key=lambda x: abs(a[x[0]][x[1]]))
        if abs(a[i][j]) <= tiny:
            break
        t = (a[j][j] - a[i][i]) / (2 * a[i][j])
        t = (1 if t >= 0 else -1) / (abs(t) + math.sqrt(t * t + 1))
        c = 1 / math.sqrt(t * t + 1)
        d = t * c
        for k in range(n):
            a[k][i], a[k][j] = c * a[k][i] - d * a[k][j], d * a[k][i] + c * a[k][j]
        for k in range(n):
            a[i][k], a[j][k] = c * a[i][k] - d * a[j][k], d * a[i][k] + c * a[j][k]
            v[k][i], v[k][j] = c * v[k][i] - d * v[k][j], d * v[k][i] + c * v[k][j]
    order = sorted(range(n), key=lambda k: a[k][k])
    return [a[k][k] for k in order], [[v[i][k] for i in range(n)] for k in order]


def centred(atoms, weight=None):
    w = [weight(a[0]) if weight else 1. for a in atoms]
    c = [sum(x * a[k] for x, a in zip(w, atoms)) / sum(w) for k in (1, 2, 3)]
    return [(a[1] - c[0], a[2] - c[1], a[3] - c[2]) for a in atoms]


def fit(a, b):
    """Best superposition of b on a (same atom order): the distance in angstrom, and the rotation as rows."""
    p, q = centred(a), centred(b)
    s = [[sum(x[i] * y[j] for x, y in zip(p, q)) for j in range(3)] for i in range(3)]
    (xx, xy, xz), (yx, yy, yz), (zx, zy, zz) = s
    k = [[xx + yy + zz, yz - zy, zx - xz, xy - yx], [yz - zy, xx - yy - zz, xy + yx, zx + xz],
         [zx - xz, xy + yx, yy - xx - zz, yz + zy], [xy - yx, zx + xz, yz + zy, zz - xx - yy]]
    total = sum(x * x for r in p + q for x in r)
    values, vectors = eigen(k)
    w, x, y, z = vectors[-1]
    turn = [[1 - 2 * (y * y + z * z), 2 * (x * y + w * z), 2 * (x * z - w * y)], [2 * (x * y - w * z), 1 - 2 * (x * x + z * z), 2 * (y * z + w * x)],
            [2 * (x * z + w * y), 2 * (y * z - w * x), 1 - 2 * (x * x + y * y)]]
    return math.sqrt(max(0., total - 2 * values[-1]) / len(a)), turn


def rmsd(a, b):
    return fit(a, b)[0]


def frame(atoms, axes=False):
    """Coordinates in the frame of the principal axes, with the three moments (or the axes themselves)."""
    p = centred(atoms, lambda e: ELEMENTS.index(e) or 1)
    w = [ELEMENTS.index(a[0]) or 1 for a in atoms]
    t = [[sum(m * ((r[0] ** 2 + r[1] ** 2 + r[2] ** 2) * (i == j) - r[i] * r[j]) for m, r in zip(w, p)) for j in range(3)] for i in range(3)]
    moments, (x, y, _) = eigen(t)
    z = [x[1] * y[2] - x[2] * y[1], x[2] * y[0] - x[0] * y[2], x[0] * y[1] - x[1] * y[0]]      # right-handed
    return [tuple(sum(r[k] * e[k] for k in range(3)) for e in (x, y, z)) for r in p], (x, y, z) if axes else moments


def same_shape(a, b, flip=False, limit=.125):
    """Whether two structures (or one and the mirror image of the other) coincide, however their atoms are numbered."""
    if len(a) != len(b):
        return False
    (p, m), (q, n) = frame(a), frame(b)
    if any(abs(x - y) > .02 * max(x, y, 1.) for x, y in zip(m, n)):
        return False
    if any(m[k + 1] - m[k] < .01 * m[k + 1] for k in (0, 1)):        # axes not defined: rely on the atom order
        return [x[0] for x in a] == [x[0] for x in b] and rmsd(a, [(x[0], x[1], x[2], -x[3]) for x in b] if flip else b) < limit
    worst = limit * limit * len(a)
    for i, j in ((1, 1), (1, -1), (-1, 1), (-1, -1)):
        k = i * j * (-1 if flip else 1)
        left, total = [(e[0], (x * i, y * j, z * k)) for e, (x, y, z) in zip(b, q)], 0.
        for (e, *_), r in zip(a, p):
            d, near = min(((r[0] - o[0]) ** 2 + (r[1] - o[1]) ** 2 + (r[2] - o[2]) ** 2, n) if el == e else (1e9, n)
                          for n, (el, o) in enumerate(left))
            total += d
            if total > worst:
                break
            del left[near]
        else:
            return True
    return False


# ---------------------------------------------------------------- files in, jobs out

Left = namedtuple('Left', 'file why src')


class InputError(Exception):
    """Something the user can put right."""


def natural(s):
    """Order of names in a file manager: numbers by their value, and a name before the longer ones that begin with it."""
    return [(8, int(x)) if x.isdecimal() else ('/\\. -_'.find(x) % 10, ord(x)) for x in re.findall(r'\d+|\D', s.lower())]


def is_own_output(folder):
    path = os.path.join(folder, 'paper.json')
    if not os.path.isfile(path):
        return False
    with open(path, encoding='utf-8', errors='replace') as f:
        return '"made by": "qm2paper' in f.read(4000)


OWN = re.compile(r'(paper(-\d+)?\.(pdf|docx|html|json)|numbers(-\d+)?\.csv|structures(-\d+)?\.xyz|figures)')


def files_below(folder, closed=None):
    """All files in a folder and its subfolders but our own. Linked folders count too, once. closed takes the errors of folders that cannot be read."""
    out, seen, tops = [], set(), [folder]
    for top in tops:
        for here, dirs, names in os.walk(top, onerror=closed.append if closed is not None else None):
            real = os.path.realpath(here)
            if real in seen:
                dirs[:] = []
                continue
            seen.add(real)
            own = is_own_output(here)
            dirs[:] = [d for d in dirs if d[0] != '.' and d != '__pycache__' and not (own and OWN.fullmatch(d))]
            tops += [x for x in (os.path.join(here, d) for d in dirs) if os.path.islink(x)]
            out += [os.path.join(here, n) for n in names if n[0] != '.' and n[:2] != '~$' and not (own and OWN.fullmatch(n))]          # ~$: a workbook is open
    return sorted(out, key=natural)


def nonsense(j):
    """What cannot be in a job that was read well, or ''."""
    if not all(x is None or math.isfinite(x) for x in [j.E, j.E0, j.H, j.G, j.ZPE, j.dH, j.dG, j.T, *j.freqs, *j.ir] + [x for a in j.atoms for x in a[1:4]]):
        return 'a number is too large'
    if j.G is not None and not j.T:
        return 'the temperature is missing'
    strange = [a[0] for a in j.atoms if a[0] not in ELEMENTS]
    return 'there is no element %s' % strange[0] if strange else ''


def read_jobs(path):
    """The jobs of one file that can be used, and why the others cannot. None if no program we know wrote it."""
    with (gzip.open if path.endswith('.gz') else open)(path, 'rb') as f:
        head = f.read(4096)
        if not head or (b'\0' in head and head[:2] not in (b'\xff\xfe', b'\xfe\xff')):
            return None
        head += f.read(300000)
    if head[:2] in (b'\xff\xfe', b'\xfe\xff'):
        head = head.decode('utf-16', 'replace').encode()
    try:
        reader = reader_for(head)
    except NotQM:
        return None
    except Unsupported as e:
        return [], [Left(path, '%s output, which is not supported' % e, None)]
    good, left = [], []
    try:
        jobs = reader(Text(path))
    except Exception as e:                                # a damaged file must not stop the others
        return [], [Left(path, 'could not be read (%s)' % (str(e) or type(e).__name__), None)]
    for j in jobs:
        why, src = '', None
        if j.special:
            why = j.special
        elif not j.done or j.error:
            why, src = ('ended with an error', j.error) if j.error else ('stops before the end of the calculation', None)
        elif j.opt and not j.converged:
            why = 'the optimisation did not converge'
        elif j.E is None:
            why = 'no %s energy found' % j.name if j.name else 'no energy found'
        elif nonsense(j):
            why = 'could not be read (%s)' % nonsense(j)
        if why:
            left.append(Left(path, why, src))
        else:
            good.append(j)
    number_structures(good)
    if len({(j.formula, j.charge, j.mult) for j in good if j.formula}) > 1 or any(j.part for j in good):
        for j in good:
            j.place = '%s#%d' % (path, j.n)
    return good, left


def number_structures(jobs):
    """Count the structures in one file. A job that starts where an earlier one ended goes on with its structure, any other begins a new one."""
    ends = {}                                                   # by molecule: the last job on every structure so far, and its radius of gyration
    for j in jobs:
        seen, at, k = ends.setdefault((j.formula, j.charge, j.mult), []), j.start or j.atoms, 0
        for k in reversed(range(len(seen))):
            o, size = seen[k]
            limit = .5 if o.freq and o.nimag != o.ts else .05   # an imaginary mode is followed to the next minimum
            if not at or not o.atoms or [a[0] for a in at] == [a[0] for a in o.atoms] and abs(gyration(at) - size) < limit and rmsd(o.atoms, at) < limit:
                seen[k] = j, gyration(j.atoms or o.atoms)
                break
        else:
            seen.append((j, gyration(j.atoms)))
            k = len(seen) - 1
        j.part = k + 1
    for j in jobs:
        j.part *= len(ends[j.formula, j.charge, j.mult]) > 1


def gyration(atoms):
    return math.sqrt(sum(x * x for r in centred(atoms) for x in r) / len(atoms)) if atoms else 0.


class Reader:
    """Reads output files, remembers them, and counts along for a progress bar."""

    def __init__(self, say=None):
        self.kept, self.tables, self.done, self.total, self.say = {}, {}, 0, 0, say or (lambda text: None)

    def __call__(self, path):
        self.done += 1
        self.say('Reading %d of %d files' % (self.done, self.total))
        try:
            at = os.stat(path)
            if not stat.S_ISREG(at.st_mode):                    # a pipe would never end
                return None
            key = path, at.st_mtime_ns, at.st_size
            if key not in self.kept:
                self.kept[key] = read_jobs(path)
            return self.kept[key]
        except (OSError, EOFError, zlib.error) as e:
            return [], [Left(path, 'cannot be opened (%s)' % (getattr(e, 'strerror', '') or e), None)]

    def table(self, path):
        """The table in a file that is no output."""
        at = os.stat(path)
        key = path, at.st_mtime_ns, at.st_size
        if key not in self.tables:
            try:
                self.tables[key] = read_table(path)
            except InputError as e:
                self.tables[key] = e
        if isinstance(self.tables[key], InputError):
            raise InputError(str(self.tables[key]))
        return self.tables[key]


# ---------------------------------------------------------------- tables: CSV and other columns of numbers

TABLE = re.compile(r'(?i)\.((csv|tsv|xvg)(\.gz)?|xls[xm])$')     # these are tables even if nobody says so
END = re.compile(r'(?i)(\.(csv|tsv|xvg|xls[xm]|dat|txt|out|gz))+$')
NO_TABLE = re.compile(r'(?i)\.(xyz|pdb|gro|cif|inp|com|gjf|mol2?|sdf|cube?|f?chk|gbw|hess|molden|wfn|py|sh|json|ya?ml|html?|docx?|pdf|png|jpe?g|svg|zip|tar)(\.gz)?$')
MOST, MOST_FILES = 12, 60                                       # figures, and tables that are read, if a whole folder was given
NOTHING = set('- – — . .. ... … ? na n/a #n/a n.a. nan nd n.d. none null #div/0! #value! #ref! #num!'.split()) | {''}
KNOWN_UNITS = set('Å ang angstrom angstroms Ang Angstrom Angstroms bohr pm nm µm μm um mm cm m fs ps ns µs μs us ms s sec K °C ° deg degree degrees rad cal kcal J kJ eV meV keV hartree hartrees Eh Ha Ry au '
                  'mol mmol M mM µM μM uM nM pM % g mg µg μg kg Da kDa amu bar atm Pa kPa MPa GPa V mV Hz kHz MHz GHz THz L mL µL μL uL ppm kT kBT RT Debye step steps frame frames'.split())
PAIR = r"<?[A-Z][a-z]?\d*'?\s?[-–]\s?[A-Z][a-z]?\d*'?>?"                 # two atoms
SOMETIMES = {'A': r'(?i)dist|length|rms|radius|coord|bond|separation|extension|displace|height|depth|thick|position|\brg\b|\brc\b|\bcv|\bxi\b|ξ|^[rd]\b|^[xyzs]$|^(?-i:%s)$' % PAIR, 'e': r'(?i)charge|^q\b', 'D': r'(?i)dipole|[µμ]', 'min': r'(?i)time|^t$', 'h': r'(?i)time|^t$', 'd': r'(?i)time|^t$'}       # units only after such names


COUNTED = r'(?i)(res(idues?|id|i)?|frames?|steps?|cycles?|iterations?|index|number|no|entry|atoms?|windows?|images?)\b\W*(\w+)?$'          # these are whole numbers
COMMON = set('absolute absorbance abundance acid activation activity additive angle apo area atom average barrier base binding bond bound calculated catalyst chain change charge closed collective compound computed concentration conformer '
             'constant contact control conversion coordinate count coverage current density depth deviation difference dihedral dipole distance dose efficiency electronic energy enthalpy entropy entry enzyme error experiment experimental final first fraction frame free frequency height holo '
             'index intensity interaction initial inverse isomer last length ligand mass loading maximum mean measured median method minimum model molecule moment mutant name native number occupancy open parameter percentage point population position potential '
             'predicted pressure probability product property protein radius rate ratio reactant reaction relative replica residual residue response root run sample score selectivity signal simulation size solvation solvent species square state '
             'step structure substrate strain stress surface system temperature thickness time torsion total transition type unbound uptake value variable variant velocity viability viscosity voltage volume water wavelength weight width wild window yield'.split())


def in_text(name):
    """The name of a column in a sentence: 'free energy' for 'Free energy', but 'Gibbs energy' and 'PMF'."""
    known = lambda w: any(x in COMMON for x in (w, re.sub('s$', '', w), re.sub('ies$', 'y', w)))
    return re.sub(r'[^\W\d_]+', lambda m: m.group().lower() if m.group()[1:].islower() and known(m.group().lower()) else m.group(), name)


class Column:
    """One column of a table. values is None if it holds words."""

    table, x, over, rows, free, bad, spare = None, None, None, (), False, (), False         # x, over (the second axis of a map) and rows: in a figure; free: values by name, which may be of all sizes; bad: rows with words among the numbers; spare: only drawn if somebody asks for it

    def __init__(self, head, name, unit, cells, values=None, errors=None, decimals=0, at=0):
        self.head, self.name, self.unit, self.cells, self.values, self.errors, self.decimals, self.at = head, name, unit, cells, values, errors, max(0, decimals), at

    def called(self, title):
        """The same column under another name, which may bring its unit along."""
        out, (name, unit) = copy.copy(self), name_and_unit(title)
        out.name, out.unit = name, unit or self.unit
        return out

    def num(self, k):
        """The number in a row, with its source."""
        return self.table.num(self, k)

    @property
    def title(self):
        return self.name + (' (%s)' % self.unit if self.unit else '')

    @property
    def short(self):
        """The name without what it stands for: 'xi' for 'xi = d1 - d2'."""
        return re.split(r'\s=\s', self.name)[0].strip() or self.name

    @property
    def word(self):
        return in_text(self.short)

    @functools.cached_property
    def basins(self):
        """The minima of a map of energies."""
        return find_basins(self) if self.unit in UNITS or energy_key(self.name) or re.search(r'(?i)pmf|free|\bfes\b', self.name) else []

    @functools.cached_property
    def digits(self):
        """The decimals to print: those of the file, if they are not too many. None: every number has three digits, because they are very small, large or different."""
        sizes = [abs(v) for v in self.values if v]
        if not sizes:
            return min(self.decimals, 2)
        if self.decimals and not self.unit and re.match(COUNTED, self.name) and all(v == int(v) for v in sizes):          # residue 40.0000
            return 0
        top, energy = max(sizes), self.unit in UNITS or self.unit == 'hartree'
        n, span = self.decimals, max(v for v in self.values if v is not None) - min(v for v in self.values if v is not None) or top
        if n > 2:                                               # one number behind the difference between the values
            n = min(n, max(0 if top >= 1e5 else {'eV': 2, 'meV': 0, 'hartree': 6}.get(self.unit, 1) if energy else max(1, 2 - math.floor(math.log10(top))), 1 - math.floor(math.log10(span))))
        if energy:
            return n
        return None if top < .01 or top >= 1e6 and span > .01 * top or self.free and top > 300 * min(sizes) and min(sizes) < 20 * 10 ** -n or self.decimals > 2 and min(sizes) < .2 * 10 ** -n else n

    def show(self, v, most=3):
        """A number of this column the way it is printed. most: its digits, if the column has numbers of all sizes."""
        if self.digits is not None or not v:
            return show(v, self.digits or 0)
        e = math.floor(math.log10(abs(v)) + 1e-12)
        return show(v, max(0, most - 1 - e)) if -4 < e < 5 else '%s × 10%s' % (show(v / 10. ** e, most - 1), small('^{%s}' % show(e, 0)))

    def text(self, k):
        """The number in a row the way it is printed."""
        typed = re.sub(r'(?i)[^\d]|(?<=\d)\s*(e|d|[×x*·]\s*10).*|(±|\+/?[-−–]|\().*', '', self.cells[k]).lstrip('0')
        whole = not re.search(r'[.,]\d', self.cells[k])
        return self.show(self.values[k], min(3, max(1, len(typed.rstrip('0') if whole else typed))))

    def full(self, k, mark):
        """The same with its error, in the decimals of the number, but so many that the error does not vanish: 12.3 ± 0.4, (1.20 ± 0.03) × 10⁶"""
        number_, e = self.text(k), self.errors[k] if self.errors else None
        if e is None:
            return mark(self.num(k), number_)
        value, times, power = number_.partition(' × 10')
        size = 10. ** math.floor(math.log10(abs(self.values[k])) + 1e-12) if times else 1.
        n = few = len(value.partition('.')[2])
        while e and n < 12 and not float('%.*f' % (n, e / size)):
            n += 1
        out = '%s ± %s' % (mark(self.num(k), value if n == few else show(self.values[k] / size, n)), show(e / size, n))
        return '(%s)%s%s' % (out, times, power) if times else out


class Sheet:
    """A table in a file, with the line that every row stands in."""

    def __init__(self, path, title, columns, at, texts, notes=(), typed=False, quantity='', topic=''):
        self.path, self.title, self.columns, self.at, self.texts, self.notes = path, title, columns, at, texts, list(notes)
        self.typed, self.quantity, self.topic = typed, quantity, topic          # typed: into the input; quantity: what all columns but the first show; topic: what the heading begins with
        self.more, self.label, self.spare, self.behind = [], '', False, False   # the other tables in the file; what tells it from them; whether it waits until somebody asks; whether it is one of the others
        for c in columns:
            c.table = self

    @property
    def place(self):
        """The file, with a line if this is not the first table in there."""
        return self.path + ('#%d' % self.at[0] if self.behind else '')

    def with_line(self, n):
        """The table in the same file that a line belongs to."""
        for t in sorted([self] + self.more, key=lambda t: t.at[0]) if n else [self]:
            if n <= t.at[-1]:
                return t
        raise InputError('%s has no table at line %d.' % (os.path.basename(self.path), n))

    @functools.cached_property
    def errors(self):
        """[(column, the one that holds its error)], as the headings say it."""
        out, have = [], [c for c in self.columns if c.values]
        for i, c in enumerate(have):
            of = error_of(c.name)
            if of is not None and not any(v is not None and v < 0 for v in c.values):
                out += [(o, c) for o in ([o for o in have[:i] if not any(o is e for _, e in out)][-1:] if not of else [o for o in have if bare(o.name) == of][:1])]
        return out

    @functools.cached_property
    def grid(self):
        """The first two columns if they are the axes of a map: there is a value for most pairs of them."""
        own = [e for _, e in self.errors]
        some = [c for c in self.columns if c.values and not any(c is e for e in own) and not c.spare]
        return tuple(some[:2]) if len(some) > 2 and is_grid(*some[:2]) and not any(re.match(r'(?i)(window|run|repl|rep\b|chain|trial|seed|copy|sample|set|model|system|traj|state|variant|mutant|compound|ligand)', c.name) for c in some[:2]) else ()

    def called(self, column):
        """What the input calls a column: its heading, or its number if that is empty or comes twice."""
        return column.head if column.head and sum(c.head == column.head for c in self.columns) == 1 else column.at

    def num(self, column, k):
        """The number in a row, with its source."""
        return Num(column.values[k], Src(self.path, self.at[k], self.texts[k][:160]), unit=column.unit)


def is_grid(a, b):
    """Whether two columns are the axes of a map: every pair comes once, and most of them are there."""
    if not a or not b or not a.values or not b.values or None in a.values or None in b.values:
        return False
    m, n = len(set(a.values)), len(set(b.values))
    return min(m, n) > 3 and len(a.values) >= .5 * m * n and len(set(zip(a.values, b.values))) == len(a.values)


def decoded(path):
    """The text of a table in whatever encoding a spreadsheet saved it."""
    with (gzip.open if path.endswith('.gz') else open)(path, 'rb') as f:
        b = f.read()
    if b[:2] in (b'\xff\xfe', b'\xfe\xff'):
        return b.decode('utf-16', 'replace')
    if b'\0' in b:
        raise InputError('%s is not a text file.' % os.path.basename(path))
    for code in ('utf-8-sig', locale.getpreferredencoding(False), 'euc_kr'):
        try:
            text = b.decode(code)
            if code != 'euc_kr' or re.search('[가-힣]{2}', text):      # one alone is more likely two signs of another encoding
                return text
        except (UnicodeDecodeError, LookupError):
            pass
    return b.decode('cp1252', 'replace')


def is_unit(text, name=''):
    """Whether it can be the unit of what is called name: 'kcal/mol', 's-1', '10^-3 M s-1', but not '298 K' or 'B3LYP'."""
    text = text.translate(DOWN)
    if squash(text) == 'au':
        return True
    if re.match(r'\s*(?!1\s*/|10\s*[\^+−-])\d', text) or re.sub(r'[^\W\d_]+|[%°\s·.*/()^×\d+−–-]', '', text):
        return False
    found = re.findall(r'°C|[%°]|[^\W\d_]+', text)
    sure = [w in KNOWN_UNITS for w in found]
    return bool(found) and all(y or w in SOMETIMES and (any(sure) or re.search(SOMETIMES[w], name)) for w, y in zip(found, sure))


def tidy_unit(text):
    """'kcal mol-1' -> 'kcal/mol', 's^-1' -> 's⁻¹', 'angstrom' -> 'Å'"""
    text = text.strip()
    if unit_of(text):
        return unit_of(text)
    text = re.sub(r'\b(A|[Aa]ng|[Aa]ngstroms?)\b', 'Å', text)
    text = re.sub(r'\b(deg|degrees?)\b', '°', text)
    text = re.sub(r'\b[uμ](?=(m|s|M|L|g)\b)', 'µ', text)
    return re.sub(r'(?<=[^\W\d_)])\s?\^?\{?([-−+]?\d+)\}?|(?<=\b10)\^\{?([-−+]?\d+)\}?', lambda m: ''.join(HIGH[c] for c in (m[1] or m[2]).replace('-', '−')), text)


def name_and_unit(text):
    """'ΔG (kcal/mol)', 'ΔG / kcal mol-1' and 'dG_kcal_mol' -> ('ΔG', 'kcal/mol')"""
    text = ' '.join(text.split())
    for k, pattern in enumerate((r'(.*?\S)(\s*)[(\[{]([^()\[\]{}]+)[)\]}]', r'(.*?\S)(\s+)/\s+(.+)', r'(.*?\S)()[,;]\s+(.+)',          # with a sign, or just behind the name
                                 r'(?i)(.*?(?:[^\W_]|[)\]>]))([ _])(kcal[ _/]?mol|kj[ _/]?mol|kcal|kj|ev|mev|hartree|ns|ps|fs|nm|ang|angstrom|deg|degrees?)', r'(.*[)\]>])(\s+)([^\s()\[\]<>]+)', '(%s)(\\s+)(A)' % PAIR)):
        m = re.fullmatch(pattern, text)
        if m and is_unit(m[3].replace('_', '/'), m[1]) and (m[2] or len(m[3]) > 1 or m[3] in '%°Å' or m[1][-1] == '_') and (k < 3 or not re.search(r'(^|\s)\d[\d.]*$', m[1])):          # not CCSD(T), nor the last 5 ps
            return name_of(m[1].rstrip('_') or m[1]), tidy_unit(m[3].replace('_', '/'))
    m = re.fullmatch(r'(.*\S)(\s+\([^()]*\))', text)          # a remark behind the unit
    name, unit = name_and_unit(m[1]) if m else ('', '')
    return (name + m[2] * (not re.search('[=,;]', m[2])), unit) if unit else (name_of(text), '')


def name_of(text):
    """The heading of a column the way it is printed."""
    text = 'Free energy' if text.strip() == 'file.free' else re.sub(r'^(dd?|(?i:delta){1,2})[ _]?(?=[GHES]($|[\W_]))', lambda m: 'Δ' * len(re.findall('(?i)delta|d', m[1])), text.strip())          # PLUMED
    return text.replace('_', ' ').strip() if re.match(r'[^\W\d_]{3,}_', text) else text


def sound(x):
    """A number, unless it is none: 1e308 stands for infinity, and 1e-320 for nothing."""
    return (x if abs(x) > 1e-100 else 0.) if abs(x) < 1e100 else None


def numeral(s, comma=False):
    """The number that a cell holds, or None. comma: 1,5 is one and a half."""
    s = s.strip()
    if s[-1:].isdecimal() and '_' not in s and not comma:
        try:
            return sound(float(s))
        except ValueError:
            pass
    s = re.sub('[−–]', '-', s)
    m = re.fullmatch(r'(.*\d[.,]?)\s*[×x*·]\s*10\s*(?:(?:\^|\*\*)?\s*\(?([-+]?\d+)\)?|([⁺⁻]?[⁰¹²³⁴-⁹]+))', s)
    if m:                                                       # 1.2 × 10^-5
        s = m[1] + 'e' + (m[2] or m[3].translate(DOWN))
    s = re.sub(r'(?<=\d)[%s](?=\d{3}(?!\d))' % ('.' if comma else ','), '', s)                    # 12,345.6
    s = s.replace(',', '.') if comma else s
    return sound(real(s)) if re.fullmatch(r'[-+]?(\d+\.?\d*|\.\d+)([eEdD][-+]?\d+)?', s) else None


def in_cell(s, comma=False):
    """(value, error, unit) of a cell such as '12.3', '12.3 ± 0.4', '12.3(4)' or '45 %'. Without a number the value is None."""
    x = numeral(s, comma)
    if x is not None or not re.search(r'\d', s):
        return x, None, ''
    s, unit = s.strip(), ''
    for m in re.finditer(r'(?<=[\d.)])\s*(?=[^\d\s.,)(])', s):
        if is_unit(s[m.end():]):
            s, unit = s[:m.start()], tidy_unit(s[m.end():])
            break
    m = re.fullmatch(r'(.*\d\.?)\s*(?:±|\+/[-−–]|\+[-−])\s*(\S+)', s) or re.fullmatch(r'(.*\d)\s+\((\d*[.,]\d+)\)', s)
    if m:
        x, e = numeral(m[1], comma), numeral(m[2], comma)
        return (x, e, unit) if x is not None and e is not None else (None, None, '')
    m = re.fullmatch(r'(.*\d)\((\d{1,2})\)', s)                 # the error of the last digits
    if m and numeral(m[1], comma) is not None:
        return numeral(m[1], comma), int(m[2]) * 10. ** -len(re.split('[.,]', m[1] + '.')[1]), unit
    return numeral(s, comma), None, unit


def in_column(cells, comma, strict):
    """(values, errors, unit) of the cells of a column. The values are None if it holds words; if strict, one is enough for that."""
    try:                                                        # nothing but numbers: the usual case, and quick
        values = [float(x) for x in cells] if not comma and '_' not in ''.join(cells) else ()
    except ValueError:
        values = ()
    if values and all(1e-100 < abs(x) < 1e100 or not x for x in values):
        return values, None, ''
    got = [in_cell(x, comma) for x in cells]
    count_, words_ = sum(x is not None for x, *_ in got), sum(x is None and y.lower() not in NOTHING for (x, *_), y in zip(got, cells))
    if not count_ or words_ > (0 if strict else count_):
        return None, None, ''
    units = {unit for x, _, unit in got if x is not None}
    return [x for x, *_ in got], [e for _, e, _ in got] if any(e is not None for _, e, _ in got) else None, units.pop() if len(units) == 1 else ''


def cut(lines, d):
    """[(line number, text, cells)] of numbered lines, cut at a sign."""
    out, at = [], 0
    reader = csv.reader(((x.strip().replace('\t', ' ') if d == ' ' else x) + '\n' for _, x in lines), delimiter=d, skipinitialspace=True)
    try:
        for cells in reader:
            cells = [c.strip() for c in cells]
            if any(cells):
                out.append((lines[at][0], lines[at][1].strip(), cells))
            at = reader.line_num
    except csv.Error:
        return []
    return out


def workbook(file):
    """[(name, lines)] of the visible sheets of a workbook. Line 5 is row 5, with its cells as the program shows them and tabs between them."""
    own = lambda x: x.tag.rpartition('}')[2]
    with zipfile.ZipFile(file) as z:
        def each(part, *names):
            """The elements with these names in a part of the file."""
            with z.open(part) as f:
                if b'<!DOCTYPE' in f.read(4096):                # no program writes one
                    raise ValueError(part)
            with z.open(part) as f:
                for _, x in ElementTree.iterparse(f):
                    if own(x) in names:
                        yield x
                        x.clear() if names == ('row',) else None

        have = set(z.namelist())
        links = {x.get('Id'): posixpath.normpath(posixpath.join('/xl', x.get('Target'))).lstrip('/') for x in each('xl/_rels/workbook.xml.rels', 'Relationship')}
        text = lambda x: ''.join(t.text or '' for r in x for t in (r if own(r) == 'r' else [r]) if own(t) == 't')          # without the readings of Japanese words
        shared = [text(x) for x in each('xl/sharedStrings.xml', 'si')] if 'xl/sharedStrings.xml' in have else []
        percent, days, codes = set(), {}, {}                    # numbers that are shown as 45 % or as a day
        for x in each('xl/styles.xml', 'numFmt', 'cellXfs') if 'xl/styles.xml' in have else ():
            codes.update({x.get('numFmtId'): x.get('formatCode', '')} if own(x) == 'numFmt' else {})
            for n, y in enumerate(x):
                k = y.get('numFmtId', '0')
                code = re.sub(r'"[^"]*"|\\.|\[(?![hms]+\])[^\]]*\]', '', codes.get(k, {'9': '%', '10': '%', '22': 'y h'}.get(k, 'y' if k in ('14', '15', '16', '17') else 'h' if k in ('18', '19', '20', '21', '45', '46', '47') else '')))
                percent |= {str(n)} if '%' in code else set()
                days.update({str(n): bool(re.search('(?i)[yd]', code))} if re.search('(?i)[ymdhs]', code) and '%' not in code else {})
        book = {own(x): x for x in each('xl/workbook.xml', 'workbookPr', 'sheets')}
        first = datetime.datetime(1904, 1, 1) if 'workbookPr' in book and book['workbookPr'].get('date1904') in ('1', 'true') else datetime.datetime(1899, 12, 30)

        def shown(c):
            """A cell as text."""
            kind, style, v = c.get('t'), c.get('s', '0'), next((x.text for x in c if own(x) == 'v'), None)
            if kind == 'inlineStr' or v is None:
                return ''.join(text(x) for x in c if own(x) == 'is')
            if kind == 's':
                return shared[int(v)]
            if kind in ('str', 'e', 'b', 'd'):
                return {'0': 'FALSE', '1': 'TRUE'}.get(v, v) if kind == 'b' else v
            if style not in days:
                return '%.15g%%' % (100 * float(v)) if style in percent else '%.15g' % float(v)
            n = round(86400 * float(v))
            day = first + datetime.timedelta(seconds=n)
            return '%d:%02d:%02d' % (n // 3600, n // 60 % 60, n % 60) if not days[style] else day.strftime('%Y-%m-%d %H:%M:%S' if n % 86400 else '%Y-%m-%d')

        out = []
        for sheet in book['sheets']:
            part = links.get(next((v for k, v in sheet.items() if k.rpartition('}')[2] == 'id'), ''), '')
            if sheet.get('state', 'visible') != 'visible' or part not in have or 'chartsheet' in part:
                continue
            lines, at = [], 0
            for row in each(part, 'row'):
                at, k, cells = int(row.get('r') or at + 1), 0, {}
                for c in row:
                    name = re.match('[A-Z]+', c.get('r') or '')
                    k = functools.reduce(lambda n, a: 26 * n + ord(a) - 64, name.group(), 0) if name else k + 1
                    if k > 16384:                               # more than a sheet has
                        raise ValueError(k)
                    cells[k] = ' '.join(shown(c).split())
                last = max((k for k, x in cells.items() if x), default=0)
                if last:
                    line_ = io.StringIO()
                    csv.writer(line_, delimiter='\t', lineterminator='').writerow([cells.get(n, '') for n in range(1, last + 1)])
                    lines.append((at, line_.getvalue()))
            out.append((sheet.get('name', ''), lines))
        return out


def read_table(path):
    """The table in a CSV file, in the first sheet with numbers of a workbook, or in any other file with columns. An InputError says why there is none."""
    called = os.path.basename(path)
    if re.search(r'(?i)\.(xlsb?|ods|numbers)$', path):
        raise InputError('%s is a workbook of %s kind. Save the sheet as CSV first.' % (called, 'an older' if path.lower().endswith('.xls') else 'another'))
    if NO_TABLE.search(path):
        raise InputError('%s is no output of Gaussian, ORCA, NWChem, Psi4, QUICK or xTB, and no table.' % called)
    if not re.search(r'(?i)\.xls[xm]$', path):
        return table_in(path, [(n, x) for n, x in enumerate(re.split('\r\n|\r|\n', decoded(path)), 1) if x.strip()])
    with open(path, 'rb') as f:
        try:
            sheets = workbook(f)
        except (zipfile.BadZipFile, zlib.error, OSError, EOFError, LookupError, ValueError, TypeError, OverflowError, RuntimeError, SyntaxError):          # damaged, no XML, or with a password
            raise InputError('%s cannot be read as a workbook.' % called)
    found = []
    for name, lines in sheets:
        try:
            found.append((name, table_in(path, lines)))
        except InputError:
            pass
    if not found:
        raise InputError('%s holds no table: there are no columns with numbers.' % called)
    (name, t), more = found[0], ['"%s"' % x for x, _ in found[1:]]
    if more:
        t.notes.append('%s: only the sheet "%s" was read. The sheet%s %s hold%s numbers too; save %s to use %s.' % (
            called, name, 's' * (len(more) > 1), listed(more), 's' * (len(more) < 2), *(('it as a file of its own', 'it') if len(more) < 2 else ('them as files of their own', 'them'))))
    return t


def table_in(path, lines):
    """The table in numbered lines of a file. If there are several, the first with a curve or a map; the others are its more."""
    asked = re.fullmatch(r'\s*"?sep=(.)"?[;,]*\s*', lines[0][1]) if lines else None          # a line for Excel
    lines, rest, found, wrong = lines[bool(asked):], 0, [], None
    for i, (n, x) in enumerate(lines):
        if x.strip() == '&' and i:                              # GROMACS begins another table
            lines, rest = lines[:i], n if i + 1 < len(lines) else 0
            break
    parts = parts_of(lines, asked.group(1) if asked else '')
    for k, (above, rows, shape, label) in enumerate(parts):
        while rows:
            try:
                t, rows = one_table(path, above, rows, shape[0] if shape else '')
            except InputError as e:
                wrong = wrong or e
                break
            if t:
                t.label, t.spare = label, len(parts) > 1 and (not shape[2] or k > 0 and len(t.at) < 2)          # a list next to curves
                found.append(t)
    if not found:
        raise wrong or InputError('%s holds no table: there are no columns with numbers.' % os.path.basename(path))
    if all(t.spare for t in found):
        for t in found:
            t.spare = False
    first = next(t for t in found if not t.spare)
    first.more = [t for t in found if t is not first]
    for t in first.more:
        t.behind = True
    if rest:
        first.notes.append('%s holds another table from line %d on, which was not read.' % (os.path.basename(path), rest))
    return first


COMMENT = re.compile(r'\s*"?(#|@|//)')


def shape_of(lines, sign=''):
    """(the sign between the columns, how many there are, whether the first holds numbers) of some lines, or None if they are no table."""
    for d in sign or '\t;,| ':
        some = [c for _, _, c in cut(lines[:200], d)]
        n, wide = max(((v, k) for k, v in Counter(map(len, some)).items() if k > 1), default=(0, 0))
        numbers_ = sum(any(in_cell(x)[0] is not None or in_cell(x, True)[0] is not None for x in c) for c in some if len(c) > 1)
        prose = d == ' ' and sum(not {'/', '=', ':', '|'}.isdisjoint(c) for c in some) >= .5 * len(some)          # E = 1.0, or 2 / 98
        if sign or n and n >= .5 * len(some) and numbers_ >= (.5 if d == ' ' else .2) * n and not prose:          # words of a text are cut at spaces too
            return d, wide, any(in_cell(c[0])[0] is not None for c in some)


LONE = re.compile(r'(?<![\w.(])[-+−]?(\d[\d.,]*|\.\d+)([eEdD][-+]?\d+)?(?![\w)])')          # one that stands alone, not that of C2 or (298 K)


def heading_rows(rows):
    """The rows above the numbers."""
    return list(itertools.takewhile(lambda x: not LONE.search(x[1]), rows[:20]))


def names_among(lines, sign=''):
    """Which places in some lines hold the names of columns below the rows of another table: words in as many columns as the numbers after them."""
    rows, out, tried = [i for i, x in enumerate(lines) if not COMMENT.match(x[1])], set(), 0
    starts = re.compile(r'\s*"?[-+−]?\.?\d')                    # a number in the first column
    for k in range(1, len(rows) - 1):
        i, text = rows[k], lines[rows[k]][1]
        after = next((j for j in rows[k + 1:k + 3] if LONE.search(lines[j][1])), None)
        if LONE.search(text) or after is None or not starts.match(lines[after][1]) or not starts.match(lines[rows[k - 1]][1]):
            continue
        tried += 1
        if tried > 400:                                         # these are no names
            return set()
        for d in sign or '\t;,| ':
            here, there = [cut([lines[j]], d) for j in (i, after)]
            if there and len(there[0][2]) > 1:
                names = heading_aside([text], d, len(there[0][2])).names if d == ' ' else here[0][2] if here else []
                if len(names) == len(there[0][2]) == len(set(names)) and all(names) and not any(x.lower() in NOTHING for x in names):
                    out.add(i)
                break
    return out


def blocks_of(rows):
    """Numbered lines divided where some are missing between them."""
    starts = [i for i in range(1, len(rows)) if rows[i][0] - rows[i - 1][0] > 1]
    return [rows[i:j] for i, j in zip([0] + starts, starts + [None])]


def lines_of_map(a, b):
    """Whether two blocks of cells differ in a column that is the same all along each of them."""
    return any(len(set(x)) == len(set(y)) == 1 and x[0] != y[0] for x, y in zip(zip(*a), zip(*b)))


def parts_of(lines, sign=''):
    """Numbered lines divided where a comment or the names of columns begin another table, which has other columns or the same ones once more: [[comments, rows, shape, label]]"""
    runs, out, last, filled, named = [[[], []]], [], (), False, names_among(lines, sign)
    for i, x in enumerate(lines):
        note = bool(COMMENT.match(x[1]))
        if filled and (note or i in named):
            runs.append([[], []])
            filled = False
        runs[-1][not note].append(x)
        filled = filled or not note and (bool(LONE.search(x[1])) or len(runs[-1][1]) > 4)
    if not any(re.search(r'\d', x) for _, rows in runs for _, x in rows):          # the names of the rows begin like a comment: #1, #2
        runs = [[[], lines]]
    if len(runs) > 200:                                         # remarks between the rows
        runs = [[[x for above, _ in runs for x in above], [x for _, rows in runs for x in rows]]]
    for above, rows in runs:
        shape, label = shape_of(rows, sign) if rows else None, ''
        how = 'other' if not out else begins(out[-1], last, above, rows, shape) if shape and out[-1][2] else ''
        if how == 'again':                                      # what is new in the comments says what is new, and what stood in its place said it before
            before, fresh = out[-1], news(above, out[-1][0])
            old = [x for x in before[0] if spoken(x[1]) and (heading_rows(before[1]) or x[1] != heading_aside([y for _, y in before[0]], *shape[:2]).line) and spoken(x[1]) not in {spoken(y) for _, y in above}]
            if not before[3] and old:
                before[3] = label_of(old[-len(fresh):])
                before[0] = [x for x in before[0] if x not in old[-len(fresh):]]
            above, rows, label = before[0] + [x for x in above if x not in fresh], (heading_rows(rows) or heading_rows(before[1])) + rows[len(heading_rows(rows)):], label_of(fresh)
        if how in ('other', 'again'):
            out.append([above, rows, shape, label])
        else:
            rows = rows[len(heading_rows(rows)) if how == 'on' else 0:]
            out[-1] = [out[-1][0] + above, out[-1][1] + rows, out[-1][2] or shape, out[-1][3]]
        last = rows
    return [y for x in out for y in sets_of(*x)]


def news(above, before):
    """The comments that were not said before, without the settings of PLUMED."""
    said = {spoken(x) for _, x in before}
    return [x for x in above if re.search(r'[^\W\d_]', spoken(x[1])) and spoken(x[1]) not in said and not re.match(r'\s*#!\s*SET\b', x[1])]


def label_of(comments):
    return ', '.join(spoken(x).rstrip(' :') for _, x in comments[-2:])[:60]


def begins(part, last, above, rows, shape):
    """What some rows below a comment or names of columns are to the part of the file before: 'other' if they are another table, 'again' if the same columns come once more, or 'on' if it goes on."""
    (before, rows0, (d0, wide0, plain0), _), (d, wide, plain_) = part, shape
    fresh, own, own0 = [x for _, x in news(above, before)], heading_rows(rows), heading_rows(rows0)
    it, old = heading_aside(fresh, d, wide), heading_aside([x for _, x in before], d, wide)
    repeated = [x for _, x in own] == [x for _, x in own0]
    if own and (fresh or not repeated):
        return 'again' if repeated else 'other'
    if d != d0 or wide != wide0 and (it.names or len(rows) > 1) or plain_ != plain0 and (plain0 or it.names):
        return 'other'
    if own0:
        cells = [x for *_, c in cut(own0[-1:], d) for x in c]
        old = Heading(cells, units=sum(bool(name_and_unit(x)[1]) for x in cells))
    now, told = [x for _, x in above if spoken(x)], [x for _, x in before if spoken(x)]
    shares = lambda a, b: any(x == y for x, y in zip(a, b))
    others_ = [x for x in told if x != old.line]                # labels and remarks
    alike = any(shares(it.names, heading_aside([x], d, wide).names) for x in others_) or old.line and spoken(old.line) in map(spoken, now)          # one of them is
    if it.names and (it.sign in tuple('|;\t') or shares(it.names, old.names) or it.units or len(now) > max(1, len(others_)) or it.sign == old.sign == ',' and told[-1:] == [old.line]) and (not alike or shares(it.names, old.names)):
        return 'other'
    if not plain_ or not fresh and not own:
        return ''
    a, b = [[c for *_, c in cut(x if len(x) > 1 else y, d) if len(c) == wide and in_cell(c[0])[0] is not None] for x, y in ((blocks_of(last)[-1], last), (blocks_of(rows)[0], rows))]
    if not a or not b or lines_of_map(a, b):
        return 'on'
    if fresh and alike:                                         # the same names under another comment, or a comment of the same kind
        return 'again'
    x, y = [[in_cell(c[0])[0] for c in t] for t in (a, b)]
    if not in_order(x) or not in_order(y):
        return 'on'
    anew = abs(y[0] - x[0]) < abs(y[0] - x[-1])                 # and not where the rows before ended
    if not fresh:
        return 'other' if anew or covers(x, y) else 'on'
    if it.names and not alike and not old.units and not own0 and (told[-1:] == [old.line] or not told) and not covers(x, y) and (anew or (above + rows)[0][0] - last[-1][0] > 1):
        return 'other'
    return 'again' if anew or covers(x, y) else 'on'


def sets_of(above, rows, shape, name):
    """A part of a file divided at its gaps, if the first column begins anew after each of them: what gnuplot calls data sets."""
    whole = [[above, rows, shape, name]]
    if not shape or not shape[2] or not 1 < len(blocks_of(rows)) < 200:
        return whole
    top = heading_rows(rows)
    blocks = blocks_of(rows[len(top):])
    cells = [[c for *_, c in cut(x, shape[0])] for x in blocks]
    if len(blocks) < 2 or any(len(x) < 3 or {len(c) for c in x} != {shape[1]} or None in (in_cell(c[0])[0] for c in x) for x in cells):
        return whole
    for a, b in zip(cells, cells[1:]):
        x, y = [[in_cell(c[0])[0] for c in t] for t in (a, b)]
        if not in_order(x) or not in_order(y) or not covers(x, y) or lines_of_map(a, b):
            return whole
    return [[above, top + x, shape, ', '.join(filter(None, [name, 'set %d' % k]))] for k, x in enumerate(blocks, 1)]


def one_table(path, aside, kept, d):
    """The table in the rows of a file, cut at a sign, and the rows that belong to another one. aside: the comments."""
    called = os.path.basename(path)
    rows = cut(kept, d) if d else []
    comma = not any(re.fullmatch(r'[-+−]?\d*\.\d+', x) for *_, c in rows for x in c) and any(
        re.fullmatch(r'[-+−]?\d*,\d+([eE][-+]?\d+)?', x) and (d != ',' or not re.fullmatch(r'[-+−]?\d{1,3}(,\d{3})+', x)) for *_, c in rows for x in c)
    full = lambda c: any(x is not None and (e is not None or not unit) for x, e, unit in (in_cell(y, comma) for y in c))
    if not any(full(c) for *_, c in rows):                      # numbers with a unit may also be the names of columns: 298 K, 310 K
        full = lambda c: any(in_cell(x, comma)[0] is not None for x in c)
    k = next((i for i, (*_, c) in enumerate(rows) if full(c)), None)
    if k is None:
        raise InputError('%s holds no table: there are no columns with numbers.' % called)
    lame = lambda x: x and x.lower() in NOTHING or re.fullmatch(r'\W*\d[\d.,eE+-]*\W*', x)          # <0.1 or n/a, in a row without other numbers
    size = {len(c) for *_, c in rows[k:k + 60]}
    names_in = lambda i: rows[i][2] if d != ' ' or len(rows[i][2]) in size else heading_aside([rows[i][1]], d, len(rows[k][2])).names          # blanks also stand within a name, and between the words of a title
    heads = [i for i in range(k) if any(rows[i][2][1:]) and not any(map(lame, rows[i][2][1:])) and names_in(i)]
    head, second, start, names, below = [], [], k, rows[k][2], [c[0] for *_, c in rows[k + 1:k + 60]]
    if not heads and below and len(set(names)) == len(names) and numeral(names[0], comma) is None and not heading_aside([x for n, x in aside if n < rows[k][0]], d, len(names)).names and (
            not names[0] or re.fullmatch(NAMED_ROWS, names[0]) or re.fullmatch(STATE_NAMES, names[0]) or all(numeral(x, comma) is not None for x in below)):
        heads, k = [k], k + 1                                   # the names of the columns are numbers
    top = heads[-1] if heads else k
    if heads:
        start, head = top + 1, names_in(top)
        bare = [re.sub(r'^[(\[]|[)\]]$', '', x) for x in head]
        if len(heads) > 1 and all(not x or is_unit(x, y) for x, y in zip(bare, names_in(heads[-2]))):
            top, head, second = heads[-2], names_in(heads[-2]), bare
    left = []
    for i in range(k + 1, len(rows)):                           # words in all columns, after a gap or for the second time
        n, _, c = rows[i]
        if (c == head or n - rows[i - 1][0] > 1) and sum(map(bool, c)) > 1 and not full(c):
            rows, left = rows[:i], [x for x in kept if x[0] >= n]
            if d == ' ' and max(Counter(len(c) for *_, c in rows).values()) < .5 * i:          # a few words before the table
                return None, left
            break
    data = rows[start:]
    wide = max(i for *_, c in data for i, x in enumerate(c, 1) if x)
    said = {m[1]: grace(m[2]) for m in (re.match(r'\s*@\s*(title|[xy]axis\s+label|s\d+\s+legend)\s+"(.*)"', x) for _, x in aside) if m}
    said = {' '.join(k.split()): v for k, v in said.items()}
    quantity, own, topic = '', [], ''                           # own: names that need no reading
    if not heads and 'xaxis label' in said:
        quantity, own, units = of_grace(said, wide - 1)
        head, own, second = [said['xaxis label']] + own, [''] + own, [''] + units
    elif not heads:
        head, topic, *_ = heading_aside([x for n, x in aside if n < data[0][0]], d, wide)
    wham, plain_ = 'Free' in head and ('Prob' in head or 'Pro' in head), [re.sub(r'_0\d{4}$', '', x) for x in head]
    title = next((x if d == ' ' else c[0] for _, x, c in rows[:top] if len(x) < 200 and (d == ' ' or c[0] and not any(c[1:]))), said.get('title', topic))
    cells = [[c[i] if i < len(c) else '' for *_, c in data] for i in range(wide)]
    columns, notes = [], []
    for i, column in enumerate(cells):
        if all(x.lower() in NOTHING for x in column):
            continue
        called_ = head[i] if i < len(head) else ''
        name, unit = (own[i], '') if i < len(own) and own[i] else name_and_unit(called_)
        if wham:
            name = {'Coor': 'Coordinate', 'Free': 'Free energy', 'Prob': 'Probability', 'Pro': 'Probability'}.get(called_, name)
        elif called_ and plain_[i] != called_ and plain_.count(plain_[i]) == 1:          # cpptraj: RMSD_00001
            name = name_of(plain_[i])
        if i < len(second) and second[i] and not unit:
            unit = tidy_unit(second[i])
        values, errors, shared = in_column(column, comma, i == 0)
        nines = {k for k, x in enumerate(column) if re.fullmatch(r'-?9{4,}(\.[09]*)?', x)} if values else ()
        if nines and max((abs(v) for k, v in enumerate(values) if v is not None and k not in nines), default=math.inf) < 100:          # a bin that was not visited
            values = [None if k in nines else v for k, v in enumerate(values)]
            notes.append('%s: "%s" in the column "%s" stands for no value.' % (called, column[min(nines)], called_ or name))
        typed = [re.match(r'[^\d%s]*[\d%s]*[%s](\d*)(?:[eEdD]([-+]?\d+))?' % ((',', '.', ',') if comma else ('.', ',', '.')), x) for x in column[:1000]] if values else []
        columns.append(Column(called_, name or 'Column %d' % (i + 1), unit or shared, column, values, errors, max([len(m[1]) - int(m[2] or 0) for m in typed if m] or [0]), i + 1))
        columns[-1].bad = [k for k, x in enumerate(column) if values and values[k] is None and x.lower() not in NOTHING]
        columns[-1].spare = called_.startswith('der_') or wham and called_[:3] == 'Pro'
    x = columns[0]
    if len(columns) > 2 and x.values and x.head.lower() in ('', 'unnamed: 0') and x.values in ([float(n) for n in range(a, len(data) + a)] for a in (0, 1)):
        columns = columns[1:]                                   # the numbers of the rows, as pandas writes them
    return Sheet(path, title, columns, [n for n, *_ in data], [x for _, x, _ in data], notes, quantity=quantity, topic=topic), left


def of_grace(said, n):
    """(what all curves show, their names, their units) from the labels of a GROMACS plot with n of them."""
    label, names_ = said.get('yaxis label', ''), [said.get('s%d legend' % i, '') for i in range(n)]
    units = re.findall(r'\(([^()]+)\)', label) if re.fullmatch(r'\([^()]+\)(,\s*\([^()]+\))*', label.strip()) else []
    if len(units) not in (0, 1, n):                             # every unit is there once
        kinds = (('K', r'temp|t-'), ('bar', r'pres'), ('kg/m^3', r'dens'), ('nm^3', r'vol'), ('nm/ps', r'box-vel'), ('nm', r'box'), ('bar nm', r'#?surf'), ('kJ/mol', ''))
        units = [next((u for u, words in kinds if u in units and re.match('(?i)' + words, x)), '') for x in names_]
    name, unit = ('', '') if units else name_and_unit(label)
    if n == 1:
        names_ = [name or names_[0] or said.get('title', '')]
    return name if n > 1 else '', [x or name for x in names_], (units * n)[:n] or [unit] * n


def grace(text):
    """The label of a GROMACS plot without its codes: 'kJ mol\\S-1\\N' -> 'kJ mol-1'"""
    text = re.sub(r'\\x(.)', lambda m: dict(zip('DabgdefyqmstwlxrpSW', 'ΔαβγδεφψθµστωλξρπΣΩ')).get(m[1], m[1]), text)
    return re.sub(r'\\(f\{[^}]*\}|.)', '', re.sub(r'\\s(.*?)\\N', r'_\1', text))


ENERGY_NAMES = (('G', r'g|gibbs|(gibbs ?)?(free ?)?energ(y|ies)(?<!^energy)(?<!^energies)|pmf|깁스 ?(자유 ?)?(에너지)?|자유 ?에너지'), ('H', r'h|enthalp(y|ies)|엔탈피'),
                ('E0', r'e0|e ?\+ ?zpe|e ?\(zpe\)|e ?zpe|zpe[- ]corrected energ(y|ies)'), ('E', r'e|((electronic|scf|total|single[- ]point) )?energ(y|ies)|e ?(el|elec|scf|tot|dft)|(전자 ?)?에너지'))
STATE_NAMES = r'(?i)(stationary )?(points?|states?|structures?|species|steps?|intermediates?|geometr(y|ies)|names?|labels?|id)|상태|구조|이름|Column 1'


def energy_key(name):
    """'dG' for 'ΔG' and 'relative free energy', 'G' for 'Gibbs energy', nothing for 'ΔG‡' and 'binding energy'"""
    text = re.sub(r'\s*\(?298(\.15)?( ?k)?\)?$|[°º]', '', ' '.join(name.lower().split()))
    bare = re.sub(r'^([δ∆] ?|rel(ative|\.)? )|[ (]+rel(ative|\.)?\)?$', '', text)
    key = next((k for k, words in ENERGY_NAMES if re.fullmatch(words, bare)), '')
    return key and 'd' * (bare != text) + key


def states_of(t, asked=''):
    """(names, {key: column}, type) if the rows of a table are states with energies, otherwise None. asked: the type that the input wants."""
    first, energies = t.columns[0], {}
    for c in t.columns[1:]:
        k = energy_key(c.name) if c.values else ''
        if k and (c.unit in UNITS or c.unit in ('hartree', '')):
            energies.setdefault(k, c)
    if not energies:
        return None
    energies = {k: c for k, c in energies.items() if k[0] != 'd' or k[1:] not in energies}
    alike = next((x for x in ALIKE if re.fullmatch('(?i)%s?' % x, first.name)), '')
    by_name = re.fullmatch(STATE_NAMES, first.name)
    places = [find_place(x) for x in first.cells if x and by_name]
    kinds = {x.kind for x in places}
    path = by_name and len(places) <= 200 and ('ts' in kinds or kinds >= {'start', 'end'}) and all((x.number or 0) < 30 for x in places)          # R150 and P45 are residues
    return ([x or 'line %d' % n for x, n in zip(first.cells, t.at)], energies, asked or alike) if asked or alike or path else None


def set_of(t, names, energies, kind):
    """The input for a set of states whose numbers are in a table, and what has none."""
    states, left, seen, main = [], [], Counter(), next(iter(energies)).lstrip('d')
    for k, name in enumerate(names):
        place = '%s#%d' % (t.path, t.at[k])
        if all(c.values[k] is None for c in energies.values()):
            left.append(Left(place, '%s has no %s' % (name, ENERGIES[main]), None))
            continue
        seen[name] += 1
        states.append({'label': name if seen[name] < 2 else '%s (%d)' % (name, seen[name]), 'files': [place]})
    out = {'name': t.title or stem_of(t.path), 'states': states}
    unit = next((c.unit for c in energies.values() if c.unit in UNITS), '')
    return dict(out, **{k: v for k, v in (('unit', unit), ('type', kind)) if v}), left


def stem_of(path):
    """'free_energy.csv' -> 'free energy'"""
    return END.sub('', os.path.basename(path)).replace('_', ' ')


PLOTS = ('line', 'points', 'map', 'bars', 'none')
ERROR = (r'(?:err(?:ors?)?|s\.? ?d\.?|s\.? ?e\.?(?: ?m\.?)?|std\.?(?: ?(?:err(?:or)?|dev(?:iation)?)\.?)?|st\.? ?dev\.?|standard (?:deviation|error)|uncertaint(?:y|ies)|unc|sigma|σ|±|\+ ?/ ?-|\+-|'
         r'95 ?% ?ci|ci(?: ?95 ?%?)?|오차|표준 ?편차)')
NAMED_ROWS = (r'(?i)(entry|no\.?|nr\.?|number|compounds?|variants?|mutants?|ligands?|systems?|methods?|conformers?|isomers?|structures?|states?|molecules?|species|samples?|names?|labels?|id|models?|runs?|sites?|'
              r'화합물|구조|이름|번호)')


def bare(text):
    """Letters and digits only, to compare names."""
    return re.sub(r'[\W_]', '', text.lower())


def error_of(name):
    """What a column is the error of: 'pmf' for 'PMF err' and 'σ(PMF)', nothing for 'error' alone. None if it is no error."""
    text = re.split(r'\s=\s', name.lower().replace('_', ' ').replace('−', '-'))[0].strip()
    if re.fullmatch(ERROR, text):
        return ''
    m = re.fullmatch(r'(.+?)[ (\[]+%s[)\]]?' % ERROR, text) or re.fullmatch(r'%s[ (\[]+(.+?)[)\]]?' % ERROR, text)
    return bare(m[1]) if m else None


TIME = re.compile(r'(?i:(simulation |elapsed )?(time|steps?|frames?|cycles?|iterations?|epochs?))|t|시간|스텝|프레임')
TIME_UNITS = 'fs ps ns µs ms s min h d step steps frame frames'.split()


class Plot:
    """A figure from columns of numbers that are no energies of states: curves, points, a map over two axes, or a row for every name. Every column of ys knows its table, its x and its rows."""

    def __init__(self, kind, x, ys, name='', axis='', over=None):
        self.kind, self.x, self.ys, self.over, self.own_axis = kind, x, ys, over, ''
        self.axis, unit = name_and_unit(axis) if axis else ('', '')
        if unit and len({y.unit for y in ys}) == 1:
            for y in ys:
                y.unit = unit
        self.parts, self.remarks = [('', self)], {}             # (name, figure) of every file that it is made of
        self.sheets = list(dict.fromkeys(y.table for y in ys))
        self.checks = [c for t in self.sheets for c in t.notes]
        for y in ys:
            y.rows = [k for k, v in enumerate(y.values) if v is not None and (kind not in ('line', 'points') or y.x.values[k] is not None)]
        alone, self.ys = [y for y in ys if not y.rows], [y for y in ys if y.rows]
        if not self.ys:
            raise InputError('%s has no numbers to draw against %s.' % (os.path.basename(ys[0].table.path), x.name))
        ys = self.ys
        self.checks += ['%s: no row has a number in both "%s" and "%s", so the column "%s" was left out.' % (os.path.basename(y.table.path), y.x.title, y.title, y.title) for y in alone]
        spoilt = [(c, k) for c in ys + [y.x for y in ys if y.x.values][:1] for k in c.bad]
        self.checks += ['%s, line %d: "%s" in the column "%s" is no number, so it was left out.' % (os.path.basename(c.table.path), c.table.at[k], c.cells[k][:40], c.head) for c, k in spoilt[:3]]
        self.checks += ['%d more cells of %s hold no number.' % (len(spoilt) - 3, os.path.basename(ys[0].table.path))] * (len(spoilt) > 3)
        self.name, self.found = name or self.sheets[0].title or self.words(), not name          # found: nobody has written the name

    def words(self):
        """'PMF against CV', 'kcat and Km by Variant'"""
        what = self.axis if self.axis and len(self.ys) > 1 else join([self.ys[0].short] + [y.word for y in self.ys[1:]]) if len(self.ys) < 4 and all(y.head for y in self.ys) else 'Values' if self.sheets[0].typed else stem_of(self.sheets[0].path)
        axes = join([c.word for c in (self.x, self.over) if c])
        return '%s %s %s' % (what, 'against' if self.kind in ('line', 'points') else 'over' if self.over else 'by', axes) if self.x.head else what

    @property
    def timed(self):
        return self.x.unit in TIME_UNITS if self.x.unit else bool(TIME.fullmatch(self.x.name))

    @property
    def basins(self):
        return self.ys[0].basins if self.over else []

    @functools.cached_property
    def turns(self):
        """The maxima and minima of every curve, if there are few enough to talk about them."""
        if self.kind != 'line' or self.timed or len(self.ys) > 3:
            return []
        out = [turning_points(y) for y in self.ys]
        return out if all(len(x) < 10 for x in out) else []


Turn = namedtuple('Turn', 'row sign word')


def least_turn(y):
    """Rises and falls below this are noise: 5 % of the range, or twice the usual error."""
    v, errors = [y.values[k] for k in y.rows], sorted(y.errors[k] for k in y.rows if y.errors and y.errors[k] is not None)
    return max(.05 * (max(v) - min(v)), 2 * errors[len(errors) // 2] if errors else 0)


def full_turn(y):
    """Whether a curve goes around in a circle, so that its ends are one point."""
    x = [y.x.values[k] for k in y.rows]
    return y.x.unit == '°' and max(x) - min(x) >= 340 and abs(y.values[y.rows[x.index(max(x))]] - y.values[y.rows[x.index(min(x))]]) <= least_turn(y)


def turning_points(y):
    """The maxima and minima of a curve from left to right. A high end is a wall and no maximum: it only counts if there is nothing between the ends."""
    rows, least, closed = sorted(y.rows, key=lambda k: y.x.values[k]), least_turn(y), full_turn(y)
    if closed:                                                  # begin and end in the lowest point
        rows = rows[:-1] if y.x.values[rows[-1]] - y.x.values[rows[0]] > 359.99 else rows
        k = min(range(len(rows)), key=lambda i: y.values[rows[i]])
        rows = rows[k:] + rows[:k + 1]
    v, out, low, high, way = [y.values[k] for k in rows], [], 0, 0, 0
    for i, x in enumerate(v):
        low, high = i if x < v[low] else low, i if x > v[high] else high
        if way >= 0 and x < v[high] - least:
            out.append((high, 1))
            low, way = i, -1
        elif way <= 0 and x > v[low] + least:
            out.append((low, -1))
            high, way = i, 1
    if not way:
        return []
    out.append((high, 1) if way > 0 else (low, -1))
    if closed:
        return sorted((Turn(rows[i], sign, 'Maximum' if sign > 0 else 'Minimum') for i, sign in out[:-1]), key=lambda t: y.x.values[t.row])
    done, inner = [], any(sign > 0 for _, sign in out[1:-1])
    for n, (i, sign) in enumerate(out):
        if sign > 0 and n in (0, len(out) - 1):
            if inner:
                continue
            i = len(v) - 1 if n else 0
        done.append(Turn(rows[i], sign, 'First point' if i == 0 else 'Last point' if i == len(v) - 1 else 'Maximum' if sign > 0 else 'Minimum'))
    return done


def heights(y, others=()):
    """(lowest, highest) value for the colours of a map, and the highest as text if some values are above. A few that are far away would take all the colours.

    others: maps in the same figure. Those with the same unit have the same colours, unless one of them would be left with a few.
    """
    one = [(z, heights(z)) for z in others if z.unit == y.unit]
    if len(one) > 1:
        low, high = min(h[0] for _, h in one), max(h[1] for _, h in one)
        if all(high - low <= 2 * (h[1] - h[0]) for _, h in one):
            return low, high, next((h[2] for _, h in one if h[1] == high), '') if any(max(z.values[k] for k in z.rows) > high for z, _ in one) else ''
    v = sorted(y.values[k] for k in y.rows)
    most = v[int(.9 * (len(v) - 1))]
    if v[-1] - v[0] <= 2 * (most - v[0]) or most == v[0]:
        return v[0], v[-1], ''
    at, digits = ticks(v[0], v[0] + 2 * (most - v[0]), 10, y.unit)
    top = next(x for x in at if x >= most)
    return v[0], top, show(top, digits)


def find_basins(y):
    """The minima of a map, the lowest first: [(row, row of the lowest pass to a lower one, row of that one)]. The water rises, and where two lakes meet there is a pass."""
    axes, v, up = [sorted({c.values[k] for k in y.rows}) for c in (y.x, y.over)], y.values, heights(y)[1]
    at = [{x: n for n, x in enumerate(a)} for a in axes]
    cells = {(at[0][y.x.values[k]], at[1][y.over.values[k]]): k for k in y.rows}
    turn = [len(a) if c.unit == '°' and a[-1] - a[0] + a[1] - a[0] > 359 else 0 for c, a in zip((y.x, y.over), axes)]          # an angle goes around
    errors = sorted(y.errors[k] for k in y.rows if y.errors and y.errors[k] is not None)
    least, home, into, out = max(.05 * (up - min(v[k] for k in y.rows)), 2 * errors[len(errors) // 2] if errors else 0), {}, {}, []

    def lake(c):
        while home[c] != c:
            home[c] = c = home[home[c]]
        return c

    for c in sorted(cells, key=lambda c: v[cells[c]]):
        near = {((c[0] + a) % turn[0] if turn[0] else c[0] + a, (c[1] + b) % turn[1] if turn[1] else c[1] + b) for a in (-1, 0, 1) for b in (-1, 0, 1)} - {c}
        lakes = {lake(n) for n in near if n in home}
        home[c] = low = min(lakes, key=lambda n: v[cells[n]], default=c)
        for n in lakes - {low}:
            home[n], into[n] = low, low
            if v[cells[c]] - v[cells[n]] > least and v[cells[n]] < up:
                out.append((v[cells[c]] - v[cells[n]], n, c))
    kept = {n: c for _, n, c in sorted(out, reverse=True)[:4]}
    kept.update({c: None for c in home if home[c] == c and v[cells[c]] < up})          # the lowest of every part that is cut off from the others

    order = sorted(kept, key=lambda n: (v[cells[n]], kept[n] is not None))[:5]          # of several at the same height the last one that is left comes first

    def goal(n):
        while n not in order:
            n = into[n]
        return n

    return [(cells[n], None if kept[n] is None else cells[kept[n]], None if kept[n] is None else cells[goal(into[n])]) for n in order]


def plot_of(t, d):
    """What a table is drawn like. d: what the input says about it."""
    cols, called = t.columns, os.path.basename(t.path)

    def column(title, ref):
        """The one that the input means by its heading, the name without the unit, or its number."""
        place, ref = [c for c in cols if c.at == ref], str(ref)
        hits = place or [c for c in cols if c.head == ref] or [c for c in cols if bare(ref) and bare(ref) in (bare(c.name), bare(c.head))] or [c for c in cols if ref == str(c.at)]
        if not hits:
            raise InputError('%s has no column "%s". It has %s.' % (called, ref, listed(['"%s"' % (c.head or c.name) for c in cols], 20)))
        return hits[0].called(title) if title else hits[0]

    numbers_, words_ = [c for c in cols if c.values], [c for c in cols if not c.values]
    given = t.errors if 'error' not in d else []
    errors, owned = {id(c.values): e.values for c, e in given[::-1]}, [e for _, e in given]
    counts = cols[0].values and cols[0].values in ([float(n) for n in range(a, len(t.at) + a)] for a in (0, 1))
    if d.get('x'):
        x = column(*d['x'][0])
    else:
        x = words_[0] if words_ and (words_[0] is cols[0] or counts or len(numbers_) - len(owned) < 2) else cols[0]
    over = column(*d['x'][1]) if len(d.get('x') or ()) > 1 else None
    if over and d.get('plot', 'map') != 'map':
        raise InputError('%s: "plot": "%s" has one column for "x", not two.' % (called, d['plot']))
    if t.grid and not set(d) & {'plot', 'x'}:
        x, over = t.grid
    elif d.get('plot') == 'map' and not over:
        taken = [x.values] + [column(*y).values for y in d.get('y', ())]
        over = next((c for c in numbers_ if not any(c.values is v for v in taken) and not any(c is o for o in owned)), None)
    if (over or d.get('plot') == 'map') and not is_grid(x, over):
        raise InputError('%s: a map needs a value for most pairs of "%s" and "%s".' % (called, x.head or x.name, over.head or over.name) if over else '%s: a map needs three columns of numbers.' % called)
    named = x.values is None or bool(re.fullmatch(NAMED_ROWS, x.name))
    if d.get('y'):
        ys = [column(*y) for y in d['y']]
    else:
        ys = [c for c in numbers_ if c.values is not x.values and not (over and c.values is over.values) and not any(c is o for o in owned) and not c.spare and not (named and counts and c is cols[0])]
    for y, (_, e) in zip(ys, d.get('error', ())):
        if e:
            errors[id(y.values)] = column('', e).values
            if errors[id(y.values)] is None or any(v is not None and v < 0 for v in errors[id(y.values)]):
                raise InputError('%s: the column "%s" holds %s.' % (called, e, 'no numbers' if errors[id(y.values)] is None else 'negative numbers, so it cannot be an error'))
            ys = [c for c in ys if c.values is not errors[id(y.values)]]
    if any(y.values is None for y in ys):
        raise InputError('%s: the column "%s" holds no numbers.' % (called, next(y.head for y in ys if y.values is None)))
    if not ys:
        raise InputError('%s has no numbers to draw against %s.' % (called, x.name))
    if named and not over and len(ys) == 2 and ys[0].unit == ys[1].unit and len(t.at) > 3 and not set(d) & {'plot', 'x', 'y'}:
        side = [next((n for n, w in enumerate(TOLD) if re.fullmatch(w, y.name)), 2) for y in ys]
        if sorted(side) == [0, 1]:                              # calculated against measured
            x, named, ys = ys[side.index(0)], False, [ys[side.index(1)]]
            d = dict(d, plot='points')
    kind = d.get('plot') or ('map' if over else 'bars' if named else 'line' if in_order(x.values) else 'points')
    if kind in ('line', 'points') and x.values is None:
        raise InputError('%s: "plot": "%s" needs numbers for "x", and "%s" holds words.' % (called, kind, x.head or x.name))
    for i, y in enumerate(ys):
        ys[i] = y = copy.copy(y)
        y.errors, y.x, y.over, y.free = errors.get(id(y.values), y.errors), x, over, kind in ('bars', 'none')
    out = Plot(kind, x, ys, d.get('name', ''), d.get('axis', '') or t.quantity * (len(ys) > 1 and x is cols[0]), over)
    out.remarks, out.own_axis = remarks(d), d.get('axis', '')
    return out


def typed_table(d, p, n):
    """The columns that stand in the input itself: lists from a JSON file or from Python."""
    columns, sizes = d['columns'], {k: len(v) for k, v in d['columns'].items()}
    if len(set(sizes.values())) > 1:
        a, b = next((a, b) for a, b in itertools.combinations(sizes, 2) if sizes[a] != sizes[b])
        raise InputError('The columns of a table must have the same length: "%s" has %d rows, "%s" has %d.' % (a, sizes[a], b, sizes[b]))
    good = lambda x: isinstance(x, (int, float)) and not isinstance(x, bool) and math.isfinite(x)
    cells = {k: ['' if x is None or isinstance(x, float) and not math.isfinite(x) else plain_number(x) if good(x) else str(x) for x in v] for k, v in columns.items()}
    made = []
    for i, (k, v) in enumerate(columns.items()):
        numeric = any(map(good, v)) and all(good(x) or not y for x, y in zip(v, cells[k]))
        name, unit = name_and_unit(k)
        made.append(Column(k, name or 'Column %d' % (i + 1), unit, cells[k], [float(x) if good(x) else None for x in v] if numeric else None, None,
                           max([len(x.partition('.')[2].partition('e')[0]) - int(x.partition('e')[2] or 0) for x in cells[k][:1000]] or [0]) if numeric else 0, i + 1))
    size = max(sizes.values())
    if not size or not any(c.values for c in made):
        raise InputError('The columns of %s hold no numbers.' % ('the table "%s"' % d['name'] if d.get('name') else 'a table'))
    texts = [', '.join('%s = %s' % (k, v[i]) for k, v in cells.items()) for i in range(size)]
    where, line_ = [m.start() for m in re.finditer(r'"columns"\s*:', p.text)], 0
    if n < len(where):                                          # the line of the first heading
        m = re.compile(r'\{\s*"').search(p.text, where[n])
        line_ = p.text.count('\n', 0, m.end()) + 1 if m else 0
    return Sheet(os.path.abspath(p.source) if p.text else 'input', '', made, [line_] * size, texts, typed=True)


def short_names(paths):
    """What tells files apart: 'WT' and 'K45A' for pmf_WT.csv and pmf_K45A.csv."""
    parts = [[y for y in re.split(r'[\s_\-/\\]+', END.sub('', x)) if y] or [x] for x in paths]
    for cut_, end in ((slice(1, None), 0), (slice(0, -1), -1)):
        while len(parts) > 1 and all(len(x) > 1 for x in parts) and len({x[end] for x in parts}) == 1:
            parts = [x[cut_] for x in parts]
    out = [' '.join(x) for x in parts]
    return out if len(set(out)) == len(out) else list(paths)


def one_figure(plots, names_, d):
    """The curves or maps of several files, or of several tables in one file, in one figure."""
    maps = all(t.over for t in plots)
    if not maps and any(t.kind not in ('line', 'points') for t in plots):
        raise InputError('Several files can only share a figure if their columns are numbers against numbers. Give each file a table of its own.')
    ys = [copy.copy(y) for t in plots for y in t.ys]
    title = plots[0].axis if plots[0].axis and len({t.axis for t in plots}) == 1 else shared_words(ys) if len({y.name for y in ys}) > 1 else ys[0].name
    for y, name in zip(ys, [name if len(t.ys) == 1 else '%s, %s' % (name, y.name) for t, name in zip(plots, names_) for y in t.ys]):
        y.name = name
    x, over = plots[0].x, plots[0].over
    topics = {t.topic for p in plots for t in p.sheets}
    name = topics.pop() if len(topics) == 1 and topics != {''} else '%s %s' % (title, 'over %s and %s' % (x.word, over.word) if maps else 'against ' + x.word) if title and x.head else ' '.join(names_[:4]) if len({t.path for p in plots for t in p.sheets}) > 1 else stem_of(x.table.path)
    typed = {t.own_axis for t in plots}
    typed = d.get('axis') or (typed.pop() if len(typed) == 1 else '')
    out = Plot('map' if maps else 'line' if all(t.kind == 'line' for t in plots) else 'points', x, ys, d.get('name') or name, typed or title, over)
    out.parts, out.found, out.remarks, out.own_axis = list(zip(names_, plots)), not d.get('name'), remarks(d), typed
    return out


def covers(a, b):
    """Whether the stretch that two curves have together is covered by both of them for the most part."""
    (a, b), (c, e) = [(min(v), max(v)) for v in (a, b)]
    return min(b, e) - max(a, c) >= .5 * (max(b, e) - min(a, c))


def told_apart(plots, root):
    """What tells figures from several files apart, or from several tables of one file."""
    first = [t.sheets[0] for t in plots]
    paths = list(dict.fromkeys(t.path for t in first if not t.typed))
    files = dict(zip(paths, short_names([relative_path(f, root) for f in paths])))
    out = ['set %d' % k if t.typed else ', '.join([files[t.path]] * (len(paths) > 1) + [t.label or t.topic or 'line %d' % t.at[0]] * (sum(x.path == t.path for x in first) > 1)) or files[t.path] for k, t in enumerate(first, 1)]
    return out if len(set(out)) == len(out) else [relative_path(t.place, root) for t in first]


def compared(plots, root):
    """Curves of the same quantity along the same stretch of the same coordinate go into one figure, and so do up to four maps of the same places."""
    def key(t):
        return [t.kind, t.sheets[0].topic] + [(c.name, c.unit) for c in (t.x, t.over, t.ys[0]) if c]

    def sections(a, b):
        """Whether both stand in one file, which calls the second something else."""
        return a.sheets[0].path == b.sheets[0].path and b.sheets[0].label

    groups = []
    for t in plots:
        single = t.kind in ('line', 'map') and len(t.ys) == 1
        for g in groups if single else ():
            if len(g[0].ys) == 1 and key(g[0]) == key(t) and len(g) < (4 if t.over else math.inf) and (sections(g[-1], t) or all(
                    covers([p.values[k] for k in g[0].ys[0].rows], [q.values[k] for k in t.ys[0].rows]) for p, q in ((g[0].x, t.x), (g[0].over, t.over)) if p)):
                g.append(t)
                break
        else:
            groups.append([t])
    return [g[0] if len(g) == 1 else one_figure(g, told_apart(g, root), {}) for g in groups]


def error_column(y):
    """What the input calls the column with the errors of another, or ''."""
    return next((y.table.called(c) for c in y.table.columns if c.values and c.values is y.errors), '')


def table_input(t, root, whole=False):
    """The entry of "tables" that gives this figure again. whole: for the window, which wants lists where the order counts."""
    first = t.parts[0][1]
    sheet = first.sheets[0]

    def ref(c):
        own = next(o for o in sheet.columns if o.at == c.at)
        return sheet.called(c) if own.title == c.title else {c.title: sheet.called(c)}

    out = dict(t.remarks, name=t.name)
    if whole and t.found:
        out[NAME] = t.name
    if sheet.typed:
        out['columns'] = {c.head: [v if v is None or v % 1 or abs(v) > 1e15 else int(v) for v in c.values] if c.values else c.cells for c in sheet.columns}
    elif len(t.parts) > 1:
        out['file'] = {name: relative_path(x.sheets[0].place, root) for name, x in t.parts}
        if whole or any(name.isdigit() for name in out['file']):          # JavaScript sorts such names
            out['file'] = [{a: x} for a, x in out['file'].items()]
    else:
        out['file'] = relative_path(sheet.place, root)
    out.update(plot=t.kind, x=[ref(first.x), ref(first.over)] if first.over else ref(first.x), y=[ref(y) for y in first.ys])
    found = [error_column(y) for y in first.ys]
    if whole or any(found) or sheet.errors:
        out['error'] = found if any(found) or whole else []
    if t.own_axis:
        out['axis'] = t.own_axis
    return out


def in_order(values):
    """Whether numbers only rise or only fall, as along a curve. Several values at every place are no curve, unless a long run has its times cut short."""
    v = [x for x in values if x is not None]
    pairs, places = list(zip(v, v[1:])), len(set(v))
    return places > 1 and (2 * places > len(v) or len(v) > 500) and (all(a <= b for a, b in pairs) or all(a >= b for a, b in pairs))


def spoken(x):
    """A comment without the signs that it begins with."""
    return re.sub(r'^\s*"?(#!?\s*FIELDS\b|[#@/!]+)', '', x).strip()


Heading = namedtuple('Heading', 'names topic line sign units', defaults=([], '', '', '', 0))
NO_COORDINATE = (r'(?i)(wild|double|triple|the|of|for|with|from|after|before|without|first|second|third|last|only|and|all|this|these|made-up|some|my|our|examples?|results?|data|set|chain|system|'
                 r'written|created|generated|made|printed|output|input|files?|by|using)')          # no first column is called so
COORDINATE = r'(?i)[^\W\d_]|time|temp(erature)?|dist(ance)?|separation|bond|angle|dihedral|torsion|phi|psi|chi\d?|xi|cv\d?|rc|(reaction )?coord(inate)?|progress|conc(entration)?|ph|λ|lambda|bin|point|res(idues?|id|nr)?|frames?|steps?|cycles?|iterations?|index|atoms?|windows?|images?'


def heading_aside(comments, d, wide):
    """What the comments above a table say, as in '# PMF: xi | F (kcal/mol)': the names of its columns, what it shows, the comment, the sign between the names, and how many have units.
    The nearest comment counts, unless another knows more units, or has a sign between the names instead of blanks."""
    best, most, near = Heading(), (-1, 0), True
    for line_ in [x for x in comments[::-1] if spoken(x) and not re.match(r'\s*#!\s*SET\b', x)]:
        x, fields = spoken(line_), re.match(r'\s*#!\s*FIELDS\b', line_)
        m = re.match(r'([^|,;\t]{1,60}?):\s+(\S.*)', x)
        for topic, text in ([(m[1], m[2])] if m else []) + [('', x)]:
            for sign in dict.fromkeys(d + '|;\t, '):
                if sign == ' ':
                    ways = [cut([(1, text)], ' '), [(1, text, re.split(r'\s+(?![(\[])', text))]]
                else:
                    ways = [cut([(1, text)], d) if sign == d else [(1, text, re.split(r'\s+\|\s+' if sign == '|' else r'\s*%s\s*(?![^()\[\]]*[)\]])' % sign, text))]]
                for names in ways:
                    names = [y for y in names[0][2] if y] if names else []
                    if len(names) != wide or '|' in names or all(numeral(y) is not None for y in names):
                        continue
                    if sign in ' ,' and (re.match(NO_COORDINATE + r'(\s|$)', names[0]) or wide == 2 and re.fullmatch(r'([^\W\d_]+ )?\d+' if sign == ',' else r'\d+', names[1])):
                        continue                                # wild type, or set 1
                    if sign == ' ' and (in_cell(names[0])[0] is not None or any(re.fullmatch(r'.*[,;:]|[=+/<>→-]+', y) for y in names[:-1])):
                        continue                                # the words of a sentence
                    if any(re.match(r'[-+]?\d[\d.]*\s+\S', y) and (sign != d or in_cell(y)[0] is None) or sign not in (d, ' ') and re.search(r'\d\.\d', re.sub(r'\([^)]*\)', '', y)) for y in names):
                        continue                                # words about results: 27 windows, 20 ps
                    units = sum(bool(unit) and numeral(name) is None for name, unit in map(name_and_unit, names))
                    known = bool(re.fullmatch(COORDINATE, name_and_unit(names[0])[0]) and not re.fullmatch('(?i)direction|component|axis|average', names[-1]))
                    rank = units, 2 if fields or known or sign in '|;\t' else 0 if topic and sign == ' ' else 1
                    if rank > most and (near or units or known or sign in d + ' |;\t' or not most[1] and all(len(y) < 25 for y in names)):
                        best, most = Heading(names, '' if re.fullmatch('(?i)columns?|fields?|format|head(er|ing)?|data|legend|order|note|where', topic) else topic, line_, '|' if fields or known else sign, units), rank
        near = False
    return best


# ---------------------------------------------------------------- jobs to states

ROLES = set('opt optimization optimisation geom freq freqs frequency frequencies vib hess sp spe single point points singlepoint '
            'energy energies ene solv solvent solvation gas smd cpcm pcm cosmo td nmr job jobs run calc calcs calculation calculations '
            'out output outputs log logs result results final restart gaussian g09 g16 orca nwchem psi4 xtb quick qm dft thermo hp hl'.split())


def meaningful(name, levels=(), strict=False):
    """'b3lyp-631gd_TS1-endo_opt' -> 'TS1-endo': drop words that name the kind of job or the level. strict: '' if nothing else is left."""
    words = [m for m in re.finditer(r'[^\s_.\-]+', name) if re.sub(r'^(opt|freq)\d$', r'\1', squash(m.group())) not in ROLES]

    def is_level(w):
        return w not in ('g1', 'g2', 'g3', 'g4', 'bd', 'scan') and method_key(w)[0] or w in levels or \
            re.fullmatch(r'(aug)?(cc)?p?v?[dtq56]z|def2\w*|6311?\w*|lanl2\w*|d[34](bj|zero)', w)

    out, end, rest = '', 0, [m for m in words if not is_level(squash(m.group()))]
    for m in rest or words * (not strict):
        out += (name[end:m.start()] if out else '') + m.group()
        end = m.end()
    return out


def words_of(label):
    return [w for w in re.split(r'[\s_\-.]+', label) if w]


class State:
    """One structure: the jobs that belong to it, and the energies worked out from them."""

    def __init__(self, label, jobs=(), group=''):
        self.label, self.jobs, self.group, self.files, self.checks = label, list(jobs), group, [], []
        self.others = []                         # levels of other structures with this name that were left out
        self.numbers, self.typed, self.counted, self.read = {}, {}, set(), {}      # numbers typed in, the same in hartree, which are relative, what the files say
        self.rows = {}                           # {key: place} of the numbers that come from a table
        self.parts, self.weight, self.is_ts, self.remarks = [], 1, None, {}
        self.T, self.P = 298.15, 1.              # what the frequency jobs are chosen by, if there are several
        self.hand = False                        # one of two products called R and S
        self.E = self.E0 = self.H = self.G = self.value = self.dE = self.share = None

    def again(self, label=''):
        """The same structure for another set, because every set works out energies of its own."""
        s = State(label or self.label, self.jobs, self.group)
        s.checks, s.others = self.checks, self.others
        return s

    @property
    def core(self):
        """The job that speaks for the structure: frequencies first, then the optimisation."""
        return min(self.jobs, key=lambda j: (not j.freq, abs((j.T or self.T) - self.T), abs((j.P or 1.) - self.P), not j.opt)) if self.jobs else None

    @property
    def made(self):
        """The job that optimised the structure, or the one that speaks for it if there is none."""
        return self.core if self.core.opt else next((j for j in self.jobs if j.opt), self.core)

    @property
    def atoms(self):
        return self.core.atoms if self.core else []

    @property
    def freqs(self):
        return self.core.freqs if self.core else []

    @property
    def key(self):
        """States can be compared when they hold the same atoms and electrons."""
        c = self.core
        if self.parts:
            return hill(sum((atoms_in(x.key[0]) for x in self.parts), Counter()).elements()), sum(x.key[1] or 0 for x in self.parts)
        return (c.formula, c.charge) if c else ('', 0)

    @property
    def ts(self):
        """What the jobs were for counts first, then the name, unless a minimum came out under a name such as TS1_r or N-Ts-imine."""
        if self.is_ts is not None:
            return self.is_ts
        place = find_place(self.label)
        if place.kind != 'ts' or any(j.ts for j in self.jobs):
            return any(j.ts for j in self.jobs)
        settled = any(j.opt for j in self.jobs) and not self.core.nimag
        return not settled or not (irc_end(place) or place.rest and self.core.freq)


def atoms_in(formula):
    n = Counter()
    for e, k in re.findall(r'([A-Z][a-z]?)(\d*)', formula):
        n[e] += int(k or 1)
    return n


ENDING = r'(?i)(\.(log|out|txt|output|gz|dat))+$'


def one_structure(jobs):
    """Whether jobs belong to the same structure: one molecule in one shape, however well it was optimised. Two like jobs on different geometries do not."""
    first, seen = next((j for j in jobs if j.freq or j.opt), jobs[0]), {}
    if len({(j.formula, j.charge, j.mult) for j in jobs}) > 1:
        return False
    for j in jobs:
        twin = seen.setdefault((kind(j), level_key(j)), j)
        for o, limit in ((first, .1), (twin, .01)):
            if o is not j and j.atoms and o.atoms and not ([a[0] for a in j.atoms] == [a[0] for a in o.atoms] and rmsd(o.atoms, j.atoms) < limit or
                                                           len(j.atoms) <= 400 and same_shape(o.atoms, j.atoms, limit=limit)):
                return False
    return True


def names(jobs, root):
    """(label, group) of every job, from its file or folder name."""
    levels, stems, held, below, inside = set(), {}, {}, {}, {}
    for j in jobs:
        levels |= {squash(x) for x in (j.basis, re.sub(r'[()]', '', j.basis), j.route and j.basis.replace('(d)', '*'), j.basis.replace('(d,p)', '**'), j.disp, 'g' + j.disp[:2]) if len(x) > 1}
    warm = {float(j.T) for j in jobs if j.T}
    for j in jobs:                                                # TS_373K.log is TS at 373 K
        stem = re.sub(r'(?i)(?<![a-z\d.])(\d+(?:\.\d+)?) ?K(?![a-z\d])', lambda m: '' if any(abs(float(m.group(1)) - x) < 1 for x in warm) else m.group(), re.sub(ENDING, '', os.path.basename(j.file)))
        stems[j] = meaningful(stem, levels)
        folder, name = os.path.split(j.file)
        held.setdefault(folder, []).append(j)
        while folder != root and len(folder) > len(root):
            below.setdefault(folder, []).append(j)
            inside.setdefault(folder, set()).add(name)
            folder, name = os.path.split(folder)
    one = functools.lru_cache(None)(lambda folder: one_structure(below[folder]))

    def climb(folder):
        while folder in below and not meaningful(os.path.basename(folder), levels):
            folder = os.path.dirname(folder)
        return folder if folder in below else root

    def home(folder):
        """The folder that a structure has for itself, with folders for steps and levels in it."""
        while folder in below:
            up, name = os.path.dirname(folder), meaningful(os.path.basename(folder), levels, True)
            if name and not (up in below and one(up) and (len(inside[up]) > 1 or name.isdecimal())):
                return folder
            folder = up
        return root

    out, places = {}, {}
    for folder, here in held.items():
        others = {stems[j] for j in here} - {''}
        at = home(folder) if folder in below and (len(others) <= 1 or one(folder)) else root
        for j in here:
            if at != root:
                out[j] = os.path.basename(at), climb(os.path.dirname(at))
                if find_place(stems[j]).kind and not find_place(os.path.basename(at)).kind:
                    places.setdefault(at, []).append(stems[j])
            elif stems[j]:
                out[j] = stems[j], climb(folder)
            elif len(others) > 1:                                 # 'final.log' next to 'start.log' and 'TS.log'
                out[j] = re.sub(ENDING, '', os.path.basename(j.file)), climb(folder)
            else:                                                 # 'opt.log' in 'ethane' is ethane, and C2H6 in 'outputs'
                top = os.path.basename(climb(folder))
                out[j] = top if meaningful(top, levels) else j.formula or top, root
    for at, found in places.items():                              # 'Y8/TS1.log' is TS1 of Y8, even if nothing else is there
        for j in below[at]:
            out[j] = min(found, key=natural), climb(at)
    return {j: (label.replace('_', ' ').strip(), group) for j, (label, group) in out.items()}


def same_name(a, b):
    return a.replace('_', ' ').lower() == b.replace('_', ' ').lower()


def kind(j):
    return 'freq' if j.freq else 'opt' if j.opt else 'sp'


def other_conditions(a, b):
    """What the thermochemistry of the first of two jobs was done at if it differs, else ''."""
    if a.T and b.T and abs(a.T - b.T) > .005:
        return '%g K, where %g K is used' % (a.T, b.T)
    return '%g atm, where %g atm is used' % (a.P, b.P) if a.P and b.P and abs(a.P - b.P) > .005 * b.P else ''


def fits(j, wanted):
    """How well a job fits a level that was asked for: 2 to the letter, 1 if only the solvent is missing."""
    return 2 if squash(wanted) == squash(level_text(j)) else 1 if squash(wanted) == squash(level_text(j, False)) else 0


def group_jobs(jobs, root, label='', wanted=''):
    """Jobs on the same structure make a state, whatever their files are called. wanted: the level asked for, which decides between structures of one name."""
    name, states, near, left = {j: (label, '') for j in jobs} if label else names(jobs, root), [], {}, []
    name.update({j: ('%s %d' % (name[j][0], j.part), name[j][1]) for j in jobs if j.part and not label})
    for j in sorted(jobs, key=lambda j: (not (j.freq or j.opt), natural(j.file), j.n)):
        spot = (j.formula, j.charge, j.mult)
        size = gyration(j.atoms)
        for s, z in sorted(near.setdefault(spot, []), key=lambda x: x[0].group != name[j][1]):
            if abs(z - size) < .01 and j.atoms and [a[0] for a in s.atoms] == [a[0] for a in j.atoms] and rmsd(s.atoms, j.atoms) < .01:
                like = [o for o in s.jobs if kind(o) == kind(j) and o.level == j.level and o.program == j.program]
                if like and s.group != name[j][1]:                # every folder keeps its own copy of a shared structure
                    continue
                twin = next((o for o in like if not other_conditions(o, j)), None)
                if twin:
                    left.append(Left(j.place, 'same structure as ' + s.label if name[j] != name[twin] else 'repeats ' + os.path.basename(twin.place), None))
                else:
                    s.jobs.append(j)
                break
        else:
            s = State(name[j][0], [j], name[j][1])
            near[spot].append((s, size))
            states.append(s)
    # what is left of the same name was optimised in another way, is an earlier step, or a single point on another geometry
    by, out = {}, []
    for s in states:
        by.setdefault((s.group, s.label, s.key, s.core.mult, s.core.part and s.core.place), []).append(s)
    ask, _, ask_geom = wanted.partition('//')
    spread = {}                                                   # level: how many names have a structure of their own there
    for same in by.values():
        for k, c in {level_key(s.core): s.core for s in same if s.core.freq or s.core.opt}.items():
            n = spread.setdefault(k, [0, 0, bool(k[4]), METHODS[c.key][1] if c.key else 2, 0, -len(spread)])
            n[:] = n[0] + c.freq, n[1] + 1, n[2], n[3], max(n[4], c.nbf or 0), n[5]

    def order(s):
        c = s.core
        modes = sum(f < 0 for f in c.freqs) if c.freq else 0
        return (-fits(s.made, ask_geom) if ask_geom else -max(fits(j, ask) for j in s.jobs) if ask else 0, not (c.freq or c.opt), [-x for x in spread.get(level_key(c), [0])],
                not c.freq, abs(modes - s.ts), not any(j.opt for j in s.jobs), -max(j.n for j in s.jobs), 'final' not in os.path.basename(c.file).lower(), s.core.E or 0.)

    for same in by.values():
        same.sort(key=order)
        main = same[0]
        for s in same[1:]:
            if not (main.atoms and s.atoms):
                main.jobs += s.jobs
                main.checks.append('%s: not all of its files give coordinates. They were taken for the same structure.' % main.label)
                continue
            other = (s.core.freq or s.core.opt) and level_key(s.made) != level_key(main.made)
            if not other and len(s.atoms) <= 400 and same_shape(main.atoms, s.atoms, limit=.03):      # only numbered differently
                main.jobs += s.jobs
                continue
            d = rmsd(main.atoms, s.atoms) if [a[0] for a in main.atoms] == [a[0] for a in s.atoms] else None
            far = 'on a geometry %.2f Å away from the optimised one' % d if d is not None else 'on another geometry than the optimised one'
            if other:
                main.others.append(level_text(s.made))
            for j in s.jobs:
                if other:
                    left.append(Left(j.place, 'another structure of %s, optimised at %s' % (main.label, level_text(s.made)), None))
                elif not (j.opt or j.freq) and not any(level_key(x) == level_key(j) for x in main.jobs):
                    main.jobs.append(j)
                    main.checks.append('%s: the %s single point was run %s.' % (main.label, level_text(j), far))
                else:
                    if j.opt and j.level == main.core.level and main.core.freq and not any(x.opt for x in main.jobs):
                        main.checks.append('%s: the frequencies were calculated %s.' % (main.label, far))
                    left.append(Left(j.place, ('earlier step of ' + main.label) if any(j.file == x.file for x in main.jobs) else
                                     '%s is taken from %s' % (main.label, os.path.basename(main.core.place)), None))
        out.append(main)
    by = {}
    for s in out:
        by.setdefault((s.group, s.label), []).append(s)
    for same in by.values():                                      # one name for several molecules, ions or spin states
        told, a = {same[0].label}, same[0].core
        for s in same[1:]:
            b = s.core
            s.label += ' ' * (b.formula != a.formula) + b.formula * (b.formula != a.formula) + (' (%s)' % signed(b.charge) if b.charge != a.charge else '')
            if s.label in told:
                s.label += ' ' + spin_state(b.mult)
            told.add(s.label)
    return out, left


def signed(charge):
    return ('%+d' % charge).replace('-', '−') if charge else '0'


def spin_state(mult):
    return dict(enumerate('singlet doublet triplet quartet quintet sextet septet'.split(), 1)).get(mult, 'multiplicity %s' % mult)


# ---------------------------------------------------------------- energies

def solvent_text(s):
    return '%s(%s)' % (s.model, s.name or ('ε = %g' % s.eps if s.eps else ''))


def level_text(j, solvent=True):
    """'SMD(water)/B3LYP-D3(BJ)/def2-TZVP'"""
    name = j.name + ('-' + j.disp if j.disp else '')
    if j.basis and not j.recipe and not re.search(r'-3c$|^GFN|^PM\d|^AM1', j.name):
        name += '/' + j.basis
    return (solvent_text(j.solvent) + '/' if solvent and j.solvent else '') + name


def level_key(j, solvent=True):
    """What must agree between jobs of different states. Programs differ in the definition of B3LYP, so they count too."""
    return (j.program.split()[0], j.name, j.disp, j.basis, j.solvent if solvent else None)


def common(items):
    return Counter(items).most_common(1)[0] if items else (None, 0)


def one_basis(states):
    """Basis sets given element by element are the same level for molecules without some of the elements."""
    groups = {}
    for s in states:
        for j in s.jobs:
            groups.setdefault((j.program, j.name, j.disp), []).append(j)
    for jobs in groups.values():
        by = {id(j): {e: n for n, el in j.basis_by for e in el} or dict.fromkeys(atoms_in(j.formula), j.basis) for j in jobs}
        whole = []                                              # [{element: basis}] of the largest molecules
        for j in sorted(jobs, key=lambda j: -len(by[id(j)])):
            if j.basis_by:
                fit = next((w for w in whole if all(w.get(e, n) == n for e, n in by[id(j)].items())), None)
                if fit is None:
                    whole.append(dict(by[id(j)]))
                else:
                    fit.update(by[id(j)])
        for s in states if whole else ():
            for k, j in enumerate(s.jobs):
                fit = next((w for w in whole if id(j) in by and by[id(j)].items() <= w.items()), {})
                rows = sorted(((n, sorted(e for e in fit if fit[e] == n)) for n in set(fit.values())), key=lambda x: (-len(x[1]), x[0]))
                if fit and basis_text(rows) != j.basis:
                    s.jobs[k] = j = copy.copy(j)                # the reader keeps the job for the next paper
                    j.basis_by, j.basis = rows, basis_text(rows)


class NoLevel(InputError):
    """No energies at the level asked for."""

    def __init__(self, wanted, levels):
        super().__init__('No energies at "%s". Levels found: %s' % (wanted, ', '.join(sorted(levels))))
        self.levels = set(levels)


def geometry(states):
    """The level that most of the structures were optimised at."""
    made = [(level_key(s.core), [level_key(j) for j in s.jobs if j.opt]) for s in states]
    return common([k if k in m else m[0] for k, m in made if m])[0]


class Recipe:
    """The one way the energies of all states of a set are put together."""

    def __init__(self, states, wanted='', others=()):
        """others: states with numbers of their own, which do not count when the level is chosen."""
        pool = [s for s in states if s.jobs]
        have = {}
        for s in pool:
            for j in s.jobs:
                have.setdefault(level_key(j), {}).setdefault(id(s), j)
        self.corr, _ = common([level_key(s.core) for s in pool if s.core.dG is not None or s.core.ZPE is not None])
        self.geom = geometry(pool) or self.corr
        enough = {k: v for k, v in have.items() if len(v) == len(pool)} or {k: v for k, v in have.items() if 2 * len(v) > len(pool)}
        if not enough and have:
            enough = dict([max(have.items(), key=lambda x: len(x[1]))])

        def worth(k):
            j = next(iter(have[k].values()))
            return METHODS[j.key][1] if j.key else 2, max(x.nbf or 0 for x in have[k].values()), bool(k[4]), k != self.geom

        self.energy, self.pair, self.sample = None, None, {}
        for k, v in have.items():
            self.sample[k] = next(iter(v.values()))
        self.notes = []
        if wanted:
            fit = {k: fits(self.sample[k], wanted.split('//')[0]) for k in have}
            if not any(fit.values()):
                raise NoLevel(wanted, {level_text(j) for j in self.sample.values()})
            self.energy = max([k for k in have if fit[k] == max(fit.values())], key=lambda k: len(have[k]))
        else:
            self.energy = max(enough, key=worth)
            for k, v in have.items():
                if k not in enough and 2 * len(v) >= len(pool) and worth(k) > worth(self.energy) and k != self.geom:
                    self.notes.append('%s energies are missing for %s, so %s was used.' % (
                        level_text(self.sample[k]), listed(s.label for s in pool if id(s) not in v), level_text(self.sample[self.energy])))
        if self.energy and not self.energy[4]:
            pairs = [(k, k[:4] + (None,)) for k in enough if k[4] and k[:4] + (None,) in enough]
            if wanted:                                          # the gas phase was asked for
                pairs = [x for x in pairs if x[1] != self.energy]
            if pairs:
                self.pair = max(pairs, key=lambda x: worth(x[0]))
        self.have = have
        for s in others:
            for j in s.jobs:
                have.setdefault(level_key(j), {}).setdefault(id(s), j)
                self.sample.setdefault(level_key(j), j)

    def levels(self):
        return {k for k in (self.energy, self.corr, self.geom) + tuple(self.pair or ()) if k}

    def text(self):
        a = level_text(self.sample[self.energy])
        b = level_text(self.sample[self.geom]) if self.geom else a
        return a + ('' if a == b else '//' + b)

    def apply(self, s):
        """Fill in E, E0, H and G of a state; say what is missing."""
        c = s.core
        j = self.have[self.energy].get(id(s))
        if j is None:
            return 'no energy at ' + level_text(self.sample[self.energy])
        E = next((x.E for x in [c] + s.jobs if level_key(x) == self.energy and x.freq), j.E)
        terms = []
        if self.pair:
            two = [self.have[k].get(id(s)) for k in self.pair]
            if None in two:
                return 'no solvation energy at ' + level_text(self.sample[self.pair[0]])
            terms = [two[0].E, two[1].E]
        s.E = Num(E + terms[0] - terms[1], how='E + E(solvent) − E(gas)', parts=[E] + terms) if terms else E
        if self.corr and level_key(c) == self.corr:
            same = self.energy == self.corr and not terms
            for total, add, how in (('E0', 'ZPE', 'E + ZPE'), ('H', 'dH', 'E + thermal correction to H'), ('G', 'dG', 'E + thermal correction to G')):
                x = getattr(c, add)
                if x is not None:
                    setattr(s, total, getattr(c, total) if same else
                            Num(s.E + x, how=how if not terms else how.replace('E +', 'E + E(solvent) − E(gas) +'), parts=[E] + terms + [x]))
        return ''


def quasi_harmonic(freqs, T, w0=100.):
    """Change of T·S (hartree) when low modes are treated as free rotors: S. Grimme, Chem. Eur. J. 2012, 18, 9955."""
    kT, total = KB_EH * T, 0.
    for f in freqs:
        if f <= 0:
            continue
        x = f / 219474.6313632 / kT                                   # h nu / kT
        ho = x / math.expm1(x) - math.log1p(-math.exp(-x))
        mu = 6.62607015e-34 / (8 * math.pi ** 2 * f * 2.99792458e10)
        mu = mu * 1e-44 / (mu + 1e-44)
        fr = .5 + math.log(math.sqrt(8 * math.pi ** 3 * mu * 1.380649e-23 * T) / 6.62607015e-34)
        total += (fr - ho) / (1 + (f / w0) ** 4)
    return total * kT


# ---------------------------------------------------------------- states to sets

# How states are called along a reaction path, in the order in which the words are looked for.
PLACES = (('ts', r'(?:tst|ts|transition ?states?|saddle(?: ?points?)?)(?: ?(\d+))?([a-z])?'),
          ('im', r'(?:im|int|inter|intermediates?|min|minimum|[im](?=\d))(?: ?(\d+))?([a-z])?'),
          ('start end', r'(?:(rc|r|re|rea|reac|react|reactants?(?: ?complex)?|sm|start|starting ?materials?|sub|substrates?|educts?|init|initial(?: ?state)?)|'
                        r'(?:pc|p|pr|prod|pdt|products?(?: ?complex)?|end|fin|final(?: ?state)?))(?: ?(\d+)([a-z])?)?'))
ALONE = {'s': 'start', 'is': 'start', 'e+s': 'start', 'es': 'start', 'ep': 'end', 'e+p': 'end', 'fs': 'end', 'i': 'im'}          # only as the whole name
Place = namedtuple('Place', 'kind number letter word rest')


@functools.lru_cache(10000)
def find_place(label):
    """'endo-TS1a' -> ('ts', 1, 'a', 'TS1a', 'endo'): what a name says about the place on the path, and the rest of the name."""
    text = re.sub(r'(?<=[a-z]{2})(?=[A-Z])', ' ', re.sub(r'[\[\]()‡*]', ' ', label))          # ReactantComplex
    text = ' '.join(re.split(r'[\s_\-.]+', text)).strip()
    if text.lower() in ALONE:
        return Place(ALONE[text.lower()], None, '', text, '')
    if re.fullmatch('(?i)[pr][ab]', text):                      # where TSa and TSb come from or lead to
        return Place('start' if text[0] in 'rR' else 'end', None, text[1], text, '')
    for kind, words in PLACES:
        for piece in text.split(' + '):                          # 'TS1 + H2O'
            m = re.search(r'(?i)(?<![a-z\d])' + words + r'(?![a-z\d])', piece)
            if m:
                number, letter = m.groups()[-2:]
                kind = ('start' if m.group(1) else 'end') if ' ' in kind else kind
                rest = ' '.join((piece[:m.start()] + ' ' + piece[m.end():]).split())
                if rest.isdecimal() and not piece[:m.start()].strip().isalpha():          # '2-ts' is number 2 of a row
                    number, rest = number or rest, ''
                return Place(kind, int(number) if number else None, letter or '', re.sub(r' (?=\d)', '', m.group()), rest)
    return Place('', None, '', label, '')


def irc_end(place):
    """'before' for TS1_r or TS1-reverse, 'after' for TS1_f or TS1-forward: the minima that a reaction path leads to."""
    m = re.fullmatch(r'(?i)(?:irc ?)?(?:(r|rev\w*|b|bwd|back\w*)|f|fwd|forw\w*)(?: ?irc)?', place.rest or place.letter) if place.kind == 'ts' else None
    return '' if not m else 'before' if m.group(1) else 'after'


def handed(states):
    """Find products called R and S, which is so if something else is the reactant."""
    pair = [s for s in states if s.label.lower() in ('r', 's') and not s.ts]
    other = any(find_place(s.label).kind == 'start' for s in states if s not in pair)
    for s in pair:
        s.hand = len(pair) == 2 and other


def stand(s):
    """Where a state stands on the path by its name. A minimum with TS in its name is no transition state."""
    p = Place('end', None, '', s.label, s.label) if s.hand else find_place(s.label)
    return p if p.kind != 'ts' or s.ts else Place(irc_end(p), p.number if irc_end(p) else None, '', p.word if irc_end(p) else s.label, '')


def is_complex(place):
    """A complex stands between the separate molecules and the path."""
    return bool(re.fullmatch(r'(?i)rc|pc|es|ep|.* ?complex', place.word))


def compete(states):
    """Whether some transition states belong to different pathways: there are too few minima for one on both sides of each."""
    minima = [stand(s).kind for s in states if not s.ts]
    return len(minima) - sum(max(0, minima.count(k) - 1) for k in ('start', 'end')) <= sum(bool(s.ts) for s in states)


def one_after_the_other(states):
    """Transition states without numbers that follow each other ('A', 'TS-AB', 'B', 'TS-BC', 'C'), and do not compete."""
    ts = [s for s in states if s.ts]
    at = [find_place(s.label) for s in ts]
    rests = Counter(stand(s).rest for s in states)
    return ts if len(ts) > 1 and not compete(states) and not any(x.number or x.letter or rests[x.rest] > 1 for x in at) else []


def in_a_row(a, b):
    """Whether two names differ only in a number or a letter at their end, such as A and B or form-1 and form-2."""
    return len({re.sub(r'(?i)((?<![a-z])[a-z]|\d+)$', '', x) for x in (a, b)}) == 1


def open_ends(states):
    """Whether the names leave open which side of a reaction is the reactant."""
    minima = [s for s in states if not s.ts]
    return len(minima) > 1 and not any(stand(s).kind in ('start', 'end', 'before', 'after') for s in minima) and \
        not in_a_row(*sorted((s.label for s in minima), key=natural)[::len(minima) - 1])


def reaction_order(states):
    """R, TS1, IM1, TS2, ..., P. Names that say nothing fill the gaps, and a path does not start or end with a transition state."""
    at, ends, ts, im, other, led = {}, {'start': [], 'end': []}, [], [], [], []
    for s in sorted(states, key=lambda s: (not s.parts, natural(s.label))):
        at[id(s)] = p = stand(s)
        (ts if s.ts else ends[p.kind] if p.kind in ends else im if p.kind == 'im' else led if p.kind else other).append(s)
    turn = [at[id(s)].number or 1 for s in ts + led]
    for s in led:                                               # TS1_r stands before TS1 and TS1_f after it
        p, n = at[id(s)], at[id(s)].number or 1
        side, far = ('start', min(turn)) if p.kind == 'before' else ('end', max(turn))
        if n == far and not ends[side]:
            ends[side].append(s)
        else:
            at[id(s)] = Place('im', n - (p.kind == 'before'), '', p.word, '')
            im.append(s)

    def like(a, b):
        """Whether the same kinds of bonds hold two states together."""
        kinds = [Counter(tuple(sorted((m.atoms[i][0], m.atoms[j][0]))) for m in s.parts or [s] for i, j in bonds(m.atoms)) for s in (a, b)]
        return kinds[0] == kinds[1] != Counter()

    for s in [s for s in other if s.parts]:                     # separate molecules stand on the side of the complex they form
        side = next((k for k in ends if any(like(s, x) for x in ends[k] if ends['start'] and ends['end'] or is_complex(at[id(x)]))), '')
        if side:
            ends[side].append(s)
            other.remove(s)
    if len(other) == len(states) - len(ts) == 2 and len(ts) < 2 and open_ends(states):
        other.sort(key=lambda s: -(s.value or 0))               # a reaction goes downhill, as far as anyone can tell
    if other and not ends['start']:
        ends['start'] = [other.pop(0)]
    if other and not ends['end']:
        ends['end'] = [other.pop()]
    step = {id(s): 1 if at[id(s)].number is None else at[id(s)].number for s in ts + im}
    step.update((id(s), k) for k, s in enumerate(one_after_the_other(states), 1))
    if ts and all(step[id(s)] > 11 and step[id(s)] % 10 == step[id(s)] // 10 + 1 for s in ts):          # TS12 joins 1 and 2
        step.update((id(s), step[id(s)] // 10) for s in ts)
    last = max([step[id(s)] for s in im] or [0])
    step.update((id(s), last + k) for k, s in enumerate(other, 1))
    im += other
    met = lambda s: (is_complex(at[id(s)]), not s.parts)        # separate molecules, then the others, then the complex they form
    if not ts:
        return sorted(ends['start'], key=lambda s: (met(s), natural(s.label))) + sorted(im, key=lambda s: step[id(s)]) + sorted(ends['end'], key=met, reverse=True)

    # TS2a, IM2a, TS2b, IM2b follow each other if all have letters and the transition states do not compete
    turns = {k for k in step.values() if not compete(states) and all(at[id(s)].letter for s in ts + im if step[id(s)] == k)}

    def row(early):
        middle = sorted(ts + im, key=lambda s: (step[id(s)], at[id(s)].letter if step[id(s)] in turns else '', (s in im) != early, at[id(s)].letter, natural(s.label)))
        return sorted(ends['start'], key=met) + middle + sorted(ends['end'], key=met, reverse=True)

    def strain(states):
        """How many neighbours of transition states are no minima, and how far the others lie above them, which happens where the order is wrong."""
        near = [(s, o) for k, s in enumerate(states) if s in ts for o in ([None] + states)[k:k + 1] + (states[k + 1:] + [None])[:1]]
        lone = [o is None or o in ts for _, o in near]
        return sum(lone), sum(max(0., (o.value or 0.) - (s.value or 0.)) for (s, o), x in zip(near, lone) if not x)

    # IM1 comes before TS1 if there is one more of them, or if it is what the reactants form when they meet, unless the energies say otherwise
    first, last = max([step[id(s)] for s in im] or [0]), max(step[id(s)] for s in ts)
    early = first > last
    if im and first == last:
        im.sort(key=lambda s: step[id(s)])
        early = not ends['start'] or bool(ends['end']) and like(im[0], ends['start'][0]) and not like(im[-1], ends['end'][-1])
    if led:
        return row(False)
    now, then = strain(row(early)), strain(row(not early))
    better = then[0] < now[0] or then[0] == now[0] and now[1] > then[1] + .005 and then[1] < max(.005, now[1] / 4)
    return row(early != better)


def shorten(states, name):
    """Drop words that all labels share when the name of the set has them already."""
    words = [words_of(s.label) for s in states]
    shared = set.intersection(*map(set, words)) & set(words_of(name)) if len(states) > 1 else set()
    for s, w in zip(states, words):
        short = ' '.join(x for x in w if x not in shared)
        if not re.search('[A-Za-z]', short):
            return
        w[:] = [short]
    for s, w in zip(states, words):
        if shared:
            s.label = w[0]


def variants(states):
    """States whose names carry an extra word, by that word: 'endo-TS' and 'exo-TS', or TS1a and TS1b. The number counts as one if each has its own R and P."""
    at = {id(s): stand(s) for s in states}
    numbers = [{p.number for p in at.values() if p.kind == k} for k in ('start', 'ts', 'end')]
    many = len(numbers[0]) > 1 and numbers[0] == numbers[1] == numbers[2] and None not in numbers[0]
    ts = [at[id(s)] for s in states if s.ts]
    alike = [[p.letter for p in ts if p.number == n and not p.rest] for n in {p.number for p in ts}]
    letters = compete(states) and any(len(x) > 1 and any(x) for x in alike)
    row, out = {id(s) for s in one_after_the_other(states)}, {}
    for s in states:
        p = at[id(s)]
        word = [str(p.number)] * (many and p.number is not None) + [p.rest or (p.letter if letters else '')]
        out.setdefault(' '.join(word).strip() if id(s) not in row else '', []).append(s)
    return out


class Set:
    """States that belong in one figure and one table."""

    def __init__(self, name, states):
        self.name, self.states, self.checks = name, states, []
        self.whole = []                              # also those that lack the energy which is shown
        self.type = self.energy = 'auto'
        self.unit, self.T, self.reference, self.recipe, self.level = 'kcal/mol', None, None, None, ''
        self.temperatures = []                       # all that the frequency jobs of every state offer
        self.settled = False                         # whether states that are gone decided on the level
        self.steady = True                           # whether all states would choose it again, now that the energy is known
        self.fixed = False                           # order given by the input
        self.found = False                           # which is the one that was found before: the window has nothing else in it yet
        self.quasi_harmonic = False
        self.standard_state, self.wanted, self.given, self.asked, self.remarks, self.numbers_in = '1 atm', '', (), None, {}, ''

    def paths(self):
        """[(name, states)]: more than one when the names say that pathways share a reactant ('endo-TS', 'exo-TS')."""
        by, spot = variants(self.states), {}
        for s in self.states:
            p = stand(s)
            spot[id(s)] = p.kind + ' complex' * is_complex(p) or ('start' if s.parts else s.label), p.number or 1
        rivals = Counter(spot[id(s)] for s in self.states if s.ts)
        named = {v: x for v, x in by.items() if v and (len(x) > 1 or x[0].ts and rivals[spot[id(x[0])]] > 1)}
        if self.type != 'reaction' or not named:
            return [('', self.states)]
        rest = [s for s in self.states if not any(s in x for x in named.values())]
        own = {v: {spot[id(s)] for s in x} for v, x in named.items()}
        out = []
        for v, x in named.items():
            way = []
            for s in self.states:                        # a state takes the place of the one without the word that it replaces
                here = [s] if s in x else [y for y in x if spot[id(y)] == spot[id(s)]] or [s] if s in rest else []
                way += [y for y in here if y not in way]
            out.append((v, way))
        if any(spot[id(s)] in o for s in rest if not spot[id(s)][0].startswith(('start', 'end')) for o in own.values()):
            out.insert(0, ('', rest))                    # some pathway goes another way than the states without a word
        return out if len(out) > 1 else [('', self.states)]

    def tops(self):
        """The highest state along each pathway."""
        ways = [x for _, x in self.paths() if len(x) > 1] or [self.states]
        return list(dict((id(s), s) for s in (max(x, key=lambda s: s.dE) for x in ways)).values())

    @property
    def pressures(self):
        """Those of the frequency jobs, in atm."""
        return sorted({float('%.4g' % (s.core.P or 1.)) for s in self.basic() if s.core.freq}) or [1.]

    @property
    def noun(self):
        """What the states of the set are called in the text."""
        if self.type == 'reaction':
            return 'stationary point' if all(any(j.opt or j.freq for j in x.jobs) for s in self.states for x in s.parts or [s]) else 'state'
        if self.type != 'isomers':
            return {'conformers': 'conformer', 'molecules': 'molecule'}.get(self.type, 'structure')
        real = [s for s in self.states if s.atoms]
        return 'state' if len(real) < len(self.states) else 'spin state' if len({s.core.mult for s in real}) > 1 and len({identity(s) for s in real}) == 1 else 'isomer'

    def job(self, s):
        """The job that gave the electronic energy of a state."""
        return self.recipe.have[self.recipe.energy].get(id(s)) if self.recipe else None

    def basic(self):
        """States with outputs of their own, the terms of sums included."""
        out = []
        for s in self.states:
            out += s.parts or [s]
        return [s for k, s in enumerate(out) if s.jobs and s not in out[:k]]


def pattern(atoms, metals=True):
    """(marks, neighbours) of all atoms: two atoms have the same mark if they are bonded alike."""
    mark, near = [a[0] for a in atoms], [[] for _ in atoms]
    for i, j in bonds(atoms):
        if metals or atoms[i][0] in NONMETALS and atoms[j][0] in NONMETALS:
            near[i].append(j)
            near[j].append(i)
    for _ in range(5):
        mark = [hash((mark[i], tuple(sorted(mark[j] for j in x)))) for i, x in enumerate(near)]
    return mark, near


def constitution(s):
    """The bonding pattern of a structure, the same for all conformers of a molecule."""
    return tuple(sorted(pattern(s.atoms)[0])) if len(s.atoms) <= 400 else s.key


NONMETALS = frozenset('H He B C N O F Ne Si P S Cl Ar Ge As Se Br Kr Te I Xe'.split())


def identity(s):
    """What all conformers of a molecule share: the bonds, the hand of every centre (or of its mirror image), E or Z. Bonds to metals come and go."""
    if len(s.atoms) > 400:
        return s.key
    mark, near = pattern(s.atoms, False)
    at, hands, sides = [a[1:] for a in s.atoms], Counter(), Counter()
    less = lambda p, q: [x - y for x, y in zip(p, q)]
    cross = lambda p, q: [p[1] * q[2] - p[2] * q[1], p[2] * q[0] - p[0] * q[2], p[0] * q[1] - p[1] * q[0]]
    dot = lambda p, q: sum(x * y for x, y in zip(p, q))
    for i, x in enumerate(near):
        if len(x) == 4 and len({mark[k] for k in x}) == 4:
            a, b, c, d = (at[k] for k in sorted(x, key=lambda k: mark[k]))
            hands[mark[i], dot(less(a, d), cross(less(b, d), less(c, d))) > 0] += 1
        for j in x:                                             # double bonds between two carbon atoms, or carbon and nitrogen
            ends = [[k for k in near[p] if k != q] for p, q in ((i, j), (j, i))]
            kinds = s.atoms[i][0] + s.atoms[j][0]
            if i < j and kinds in ('CC', 'CN', 'NC') and all(len(e) == (2 if s.atoms[p][0] == 'C' else 1) and len({mark[k] for k in e}) == len(e) for p, e in zip((i, j), ends)) and \
                    math.dist(at[i], at[j]) < (1.39 if kinds == 'CC' else 1.31):
                (p, q), axis = (at[max(e, key=lambda k: mark[k])] for e in ends), less(at[j], at[i])
                sides[tuple(sorted((mark[i], mark[j]))), dot(cross(less(p, at[i]), axis), cross(less(q, at[j]), axis)) > 0] += 1
    flipped = Counter({(m, not up): n for (m, up), n in hands.items()})
    return tuple(sorted(mark)), min(tuple(sorted(hands.items())), tuple(sorted(flipped.items()))), tuple(sorted(sides.items()))


def most_stable(choices):
    """The lowest of some conformers, or of some sums that differ in a conformer."""
    own = {id(x): x.again() for s in choices for x in s.parts or [s]}
    one_basis(own.values())
    r = Recipe(list(own.values()))
    lost = [r.apply(x) for x in own.values()]
    a = 'E' if any(lost) or any(x.G is None for x in own.values()) else 'G'
    return min(choices, key=lambda s: sum(getattr(own[id(x)], a) or 0. for x in s.parts or [s]))


def add_up(parts, group=''):
    """Separate molecules as one state: 'A + B', '2 A'."""
    s = State(' + '.join('%d %s' % (n, a) if n > 1 else a for a, n in Counter(x.label for x in parts).items()), group=group)
    s.parts = list(parts)
    return s


def partners(by, key):
    """Sums of two or three separate molecules that have the composition key."""
    lone, whole = [], atoms_in(key[0])
    for k, v in by.items():
        if k != key and not any(s.ts for s in v) and not atoms_in(k[0]) - whole:
            alike = {}                                          # conformers called A-1 and A-2 are one molecule, cis and trans or R and P are two
            for s in v:
                alike.setdefault((re.sub(r'(?i)([\s_\-.]+(c|conf\w*?|rot\w*?)?[\s_\-.]*([a-z]|\d+)|\d+)$', '', s.label), constitution(s) if len(v) > 1 else ''), []).append(s)
            lone += [most_stable(x) if len(x) > 1 else x[0] for x in alike.values()]
    lone = [s.again() for s in lone[:14]]
    out = [x for n in (2, 3) for x in map(add_up, itertools.combinations_with_replacement(lone, n)) if x.key == key]
    sides = {}
    for x in out:
        sides.setdefault(tuple(sorted((s.key, constitution(s)) for s in x.parts)) if len(out) > 1 else '', []).append(x)
    if len(sides) + sum(not s.ts and stand(s).kind != 'im' for s in by.get(key, ())) > 1:          # conformers on one side
        out = [most_stable(x) if len(x) > 1 else x[0] for x in sides.values()]
    return out


def balanced(states):
    """The two sides of the one reaction in which all molecules take part, or all that are called reactants and products."""
    sums, hits, kind = {}, [], {id(s): stand(s).kind for s in states}
    for n in (1, 2, 3):
        for parts in itertools.combinations_with_replacement(states[:14], n):
            sums.setdefault(add_up(parts).key, []).append(parts)
    for v in sums.values():
        for a, b in itertools.combinations(v, 2):
            used, kinds = {id(s) for s in a + b}, [{kind[id(s)] for s in x} for x in (a, b)]
            if len(used) == len(set(map(id, a))) + len(set(map(id, b))) and (len(used) == len(states) or sorted(map(sorted, kinds)) == [['end'], ['start']]):
                hits.append((a, b))
    return hits[0] if len(hits) == 1 else ()


def make_sets(states):
    """Sort states into sets: one per folder and composition, with separate molecules added up where that fits."""
    sets, left, groups = [], [], {}
    for s in states:
        groups.setdefault(s.group, []).append(s)
    for folder, members in groups.items():
        by, base = {}, os.path.basename(folder).replace('_', ' ')
        for s in members:
            by.setdefault(s.key, []).append(s)
        added = {k: partners(by, k) for k, v in by.items() if len(v) > 1 or any(s.ts for s in v)}
        if not added and len(members) > 1:
            own = [s.again() for s in members]
            for parts in balanced(own):
                k = add_up(parts).key
                added.setdefault(k, []).extend([add_up(parts)] if len(parts) > 1 else [])
        summed = {j.place for v in added.values() for x in v for s in x.parts for j in s.jobs}
        main = [k for k in added if added[k] or any(s.ts for s in by[k]) or not {j.place for s in by[k] for j in s.jobs} <= summed]
        singles = [s for k, v in by.items() if k not in main for s in v]
        for k in main:
            ion = ' (%s)' % signed(k[1]) if k[1] and any(x[0] == k[0] and x is not k for x in main) else ''
            found = Set(base if len(main) == 1 else '%s, %s%s' % (base, k[0], ion), by.get(k, []) + added[k])
            handed(found.states)
            by_word = variants(found.states)
            starts = {v: {stand(s).word.lower() for s in x if stand(s).kind == 'start'} for v, x in by_word.items()}
            for v, x in by_word.items():                        # a variant with a reactant of its own stands alone, if a reaction is left without it
                if v and len(by_word) > 1 and len(x) > 1 and starts[v] and ('' not in by_word or starts[v] & starts['']):
                    sets.append(Set('%s, %s' % (found.name, v), x))
                    found.states = [s for s in found.states if s not in x]
            if found.states:
                sets.append(found)
        if not main and singles:
            sets.append(Set(base, singles))
        elif singles:
            left += [Left(j.place, 'another composition (%s%s) than the rest of the set' % (s.key[0], ', charge %+d' % s.key[1] if s.key[1] else ''), None)
                     for s in singles for j in s.jobs if j.place not in summed]
    for g in sets:
        shorten(g.states, g.name)
        cut = [re.match(r'(\d+)[\s_\-.]+(.*[A-Za-z].*)', s.label) for s in g.states]
        if len(cut) > 2 and all(cut) and any(s.ts for s in g.states):       # '01_cis', '02_ts', '03_trans': numbered along the path
            row = sorted(zip([int(m.group(1)) for m in cut], [m.group(2) for m in cut], g.states), key=lambda x: x[0])
            at = [1 if s.ts else {'start': 0, 'end': 2}.get(find_place(name).kind, 1) for _, name, s in row]
            if len({n for n, *_ in row}) == len(row) and row[0][0] < 2 and row[-1][0] <= 2 * len(row) and at == sorted(at) and not (row[0][2].ts or row[-1][2].ts):
                g.states, g.fixed = [s for *_, s in row], True
            if len({name for _, name, _ in row}) == len(row):
                for _, name, s in row:
                    s.label = name
    return sets, left


UNITS = {'kcal/mol': EH_KCAL, 'kJ/mol': EH_KJ, 'eV': EH_EV, 'meV': EH_EV * 1000}
ENERGIES = {'E': 'electronic energy', 'E0': 'electronic energy with zero-point correction', 'H': 'enthalpy', 'G': 'Gibbs energy'}
MISSING = {'E': 'no electronic energy', 'E0': 'no zero-point energy (no frequency job)', 'H': 'no enthalpy (no frequency job)',
           'G': 'no Gibbs energy (no frequency job)'}


def modes_left(s):
    """Imaginary modes beyond the one a transition state has."""
    return sum(f < 0 for f in s.freqs) - (1 if s.ts else 0)


ALIKE = 'conformers', 'isomers'                                 # sets that are compared with their most stable member


def zero_of(st, states):
    """The state that is set to zero: the one asked for, the most stable conformer, or the first."""
    if st.reference:
        ref = next((s for s in st.states if s.label == st.reference), None) or next((s for s in st.states if same_name(s.label, st.reference)), None)
        if ref is None:
            raise InputError('The reference "%s" is not one of the states: %s' % (st.reference, ', '.join(s.label for s in st.states)))
        return ref
    return min(states, key=lambda s: getattr(s, st.energy)) if st.type in ALIKE else st.states[0]


def able(states, energy):
    """The states that can have this energy at all, and its kind: Gibbs energies need frequencies, and these at the level that most have."""
    for kind, part in (('G', 'dG'), ('H', 'dH'), ('E0', 'ZPE')):
        have = [s for s in states if s.jobs and getattr(s.core, part) is not None]
        usual, _ = common([level_key(s.core) for s in have])
        have = [s for s in have if level_key(s.core) == usual]
        if have and (energy == kind or energy == 'auto' and kind != 'H' and 2 * len(have) >= len(states)):
            return have, kind
    return states, 'E'


def judges(basic, energy, level=''):
    """(states without a number of their own, those of them that decide on the level, the kind of energy that these have)"""
    free = [s for s in basic if not (s.typed if energy == 'auto' else energy in s.typed)] or basic
    fit = [s for s in free if level and any(fits(j, level.split('//')[0]) for j in s.jobs)]
    return (free,) + able(fit or free, energy)


def missing(s, kind, recipe):
    """Why a state has no such energy."""
    c = s.core
    if kind != 'E' and c and c.freq and recipe and recipe.corr not in (None, level_key(c)):
        return 'frequencies at %s, where %s is used' % (level_text(c), level_text(recipe.sample[recipe.corr]))
    return MISSING[kind]


def evaluate(st, level=''):
    """Work out energies, order, populations and checks of a set. Returns what had to be left out."""
    left, basic, first, every = [], st.basic(), st.states[:], [x for s in st.states for x in s.parts + [s]]
    handed(st.states)
    names_, auto = [s.label.lower() for s in st.states], st.type == 'auto'
    if auto:
        ends = {p.kind for p in map(find_place, names_) if not p.rest and p.word.lower() not in ALONE} >= {'start', 'end'}
        real = [s for s in st.states if s.jobs or s.parts]
        path = ends or any(s.ts for s in st.states) and not all(s.ts for s in st.states) or len(st.states) == 1 and st.states[0].ts or any(s.parts for s in st.states)
        if len({s.key[0] for s in real}) > 1:
            st.type = 'molecules'
            if path:
                st.checks.append('%s hold different atoms, so their energies are not compared.' % listed('%s (%s)' % (s.label, s.key[0]) for s in real))
        else:
            st.type = 'reaction' if path else 'molecules' if len({s.key for s in real}) > 1 else 'single' if len(st.states) < 2 else \
                'conformers' if len(real) == len(st.states) and len({s.core.mult for s in real}) == 1 and len({identity(s) for s in real if s.atoms}) < 2 else 'isomers'

    def drop(s, why):
        """Take a state out, and the sums that need it."""
        left.extend(Left(j.place, why, None) for j in s.jobs)
        for x in [x for x in st.states if x is s or s in x.parts]:
            st.states.remove(x)
            if x.parts:
                st.checks.append('%s was left out, because %s has %s.' % (x.label, s.label, why))
                rest = [y for y in dict.fromkeys(x.parts) if y is not s and not any(y in z.parts or y is z for z in st.states)]
                left.extend(Left(j.place, 'only needed for %s, which was left out' % x.label, None) for y in rest for j in y.jobs)
                basic[:] = [y for y in basic if y not in rest]
        if s in basic:
            basic.remove(s)

    def conditions(a, usual):
        """The temperature or pressure that most structures have, and those that all have."""
        have = [{round(getattr(j, a), 2) for j in s.jobs if j.freq and getattr(j, a) and j.T} for s in basic]
        have = [x for x in have if x]
        count = Counter(v for x in have for v in x)
        return max(count, key=lambda v: (count[v], -abs(v - usual))) if count else usual, sorted(v for v in count if count[v] == len(have)), sorted(count)

    if st.type == 'conformers':
        remove_copies(st, drop)
    T, st.temperatures, offered = conditions('T', 298.15)
    P = conditions('P', 1.)[0]
    for s in basic:                                             # of frequency jobs under several conditions one is used
        s.T, s.P = st.T or T, P
        for j in s.jobs[:]:
            other = j.freq and j is not s.core and not j.opt and level_key(j) == level_key(s.core) and other_conditions(j, s.core)
            if other:
                s.jobs.remove(j)
                left.append(Left(j.place, 'frequencies at ' + other, None))
    everyone = basic[:]
    if basic:
        one_basis(basic)
        free, full, kind = judges(basic, st.energy, level)
        st.recipe = r = Recipe(full, level, basic)
        st.checks += r.notes
        for s in basic[:]:
            why = r.apply(s)
            if why and s in free:
                drop(s, why if s in full or s.core.freq or kind == 'E' else MISSING[kind])
        for key in {s.key for s in basic}:                     # one basis set size per composition
            sizes = {id(s): r.have[r.energy][id(s)].nbf for s in free if s.key == key and s in basic}
            usual, _ = common([n for n in sizes.values() if n])
            for s in basic[:]:
                n = sizes.get(id(s))
                if usual and n and n != usual:
                    drop(s, '%d basis functions where the others have %d' % (n, usual))
        if st.quasi_harmonic:
            for s in basic:
                if s.G is not None and not s.core.qrrho:
                    d = quasi_harmonic(s.freqs, s.core.T)
                    s.G = Num(s.G - d, how='G with quasi-harmonic entropy', parts=[s.G])
        if st.standard_state == '1 M':
            for s in basic:
                if s.G is not None:
                    s.G = Num(s.G + KB_EH * s.core.T * math.log(.0820573661 * s.core.T / (s.core.P or 1.)), how='G at 1 M', parts=[s.G])

    for s in every:                                             # numbers typed in replace those of the files
        s.read = {a: getattr(s, a) for a in s.typed}
        for a, v in s.typed.items():
            setattr(s, a, v)
    for s in st.states:                                         # sums
        for a in ENERGIES if s.parts else ():
            v, loose = [getattr(x, a) for x in s.parts], {a in x.counted for x in s.parts}
            if None not in v and len(loose) == 1:
                setattr(s, a, Num(sum(v), how=' + '.join(x.label for x in s.parts), parts=v))
                s.typed.update({a: getattr(s, a)} if True in loose else {})
                s.counted.update({a} if True in loose else ())

    if st.energy == 'auto':
        have = {a: sum(getattr(s, a) is not None for s in st.states) for a in ENERGIES}
        typed = [a for a in ('G', 'H', 'E0', 'E') if any(a in s.typed for s in every)]
        half = [a for a in ('G', 'E0', 'E') if 2 * have[a] >= max(1, len(st.states))]
        st.energy = ([a for a in typed if have[a] == len(st.states)] or half or typed or ['E'])[0]
        if st.energy == 'G' and not typed and 2 * sum(modes_left(s) >= 3 for s in basic) >= len(basic) > 0:
            st.energy = 'E0'
    for a in ENERGIES:                                          # relative numbers next to total energies count from the reference
        loose = [s for s in st.states if a in s.counted]
        total = [s for s in st.states if s not in loose and getattr(s, a) is not None]
        if not loose or not total:
            continue
        ref = zero_of(st, total if a == st.energy else st.states[:1])
        own = ref.read.get(a) if ref in loose else getattr(ref, a)
        if own is None and a == st.energy:
            raise InputError('%s has a relative number and %s a total energy. Give %s its "files" too, or give every state a number.' % (ref.label, total[0].label, ref.label)
                             if ref in loose else '%s has no %s, so the relative number of %s has nothing to count from.' % (ref.label, ENERGIES[a], loose[0].label))
        for s in loose:
            v = s.typed[a]
            setattr(s, a, None if own is None else Num(own + v - (ref.typed[a] if ref in loose else 0), v.src, 'typed in'))
    for s in basic:                                             # the molecules of a sum are not states themselves
        s.value = getattr(s, st.energy)
    for s in st.states[:]:
        s.value = getattr(s, st.energy)
        if s.value is None and s in st.states:
            if s.jobs or s.parts:
                x = next((x for x in s.parts if getattr(x, st.energy) is None), s)
                drop(x, missing(x, st.energy, st.recipe))
            else:
                raise InputError('%s has no %s.' % (s.label, st.energy))
    if st.recipe:
        r.geom = geometry([s for s in full if s in basic]) or r.corr                 # of those that stay
        st.level = r.text()
    if not st.states:
        return left

    if auto and len(st.states) == 1:
        st.type = 'single'
    if st.type == 'reaction' and not st.fixed:
        st.states = reaction_order(st.states)
    elif st.type in ALIKE and (st.found or not st.fixed):
        st.states.sort(key=lambda s: s.value)
    elif not st.fixed:
        st.states.sort(key=lambda s: natural(s.label))
    if st.type == 'reaction' and (st.found or not st.fixed) and open_ends(st.states):
        st.checks.append('The names do not say which side is the reactant. %s was taken%s.' % (
            st.states[0].label, ' because it is higher in energy' if len(st.states) - sum(bool(s.ts) for s in st.states) == 2 and st.states[0].value > st.states[-1].value else ''))
    st.whole = first if st.fixed else st.states[:]
    order = reaction_order(first) if st.type == 'reaction' else st.states + [s for s in first if s not in st.states]
    for k, s in enumerate(order):                               # what was left out, each after the one that it follows
        if s not in st.whole:
            st.whole.insert(st.whole.index(order[k - 1]) + 1 if k else 0, s)

    factor, ref, st.asked = UNITS[st.unit], zero_of(st, st.states), st.reference
    if st.type in ('reaction',) + ALIKE:
        st.reference = ref.label
        for s in st.states:
            x = (s.value - ref.value) * factor
            same = s.value.how == 'typed in' and abs(s.typed[st.energy] * factor - x) < 1e-6          # the number itself is written in the input
            s.dE = Num(round(x, 9) if same else x, s.value.src if same else None,
                       '(%s) × %.4f' % (minus(s, ref), factor) if s is not ref else 'zero of the scale', (s.value, ref.value) if s is not ref else (s.value,))
        spread = max(s.dE for s in st.states) - min(s.dE for s in st.states)
        guess = 'numbers_in' not in st.given and any(v.unit == 'hartree' for s in every for v in s.numbers.values())
        if spread / factor > .8 and guess:
            raise InputError('The energies typed in differ by %.0f %s when read as hartree. For relative energies use "d%s", or say "numbers_in": "%s".' % (
                spread, st.unit, st.energy, st.unit))
        if spread / factor > (.3 if guess else .8):
            st.checks.append('The energies span %.0f %s%s, far more than isomers usually do.' % (spread, st.unit, ' when read as hartree' * guess))
    printed = [s.core.T for s in basic if s.core and s.core.T]
    if st.T is None:
        st.T = float(common(printed)[0]) if printed else 298.15 if basic or st.type == 'conformers' else None
    elif printed and st.energy in 'GH' and all(abs(t - st.T) > .5 for t in printed):
        raise InputError('The outputs give %s at %s K. For %.2f K, run the frequency jobs again at that temperature.' % (
            ENERGIES[st.energy].replace('y', 'ies'), listed('%.2f' % t for t in offered), st.T))
    if st.type == 'conformers':
        low = min(s.value for s in st.states)
        w = [s.weight * math.exp(-(s.value - low) / (KB_EH * st.T)) for s in st.states]
        for s, x in zip(st.states, w):
            s.share = Num(x / sum(w), None, 'Boltzmann weight at %g K' % st.T, (s.value,))
    st.checks += list(checks_of(st, st.basic()))
    kept = [s for s in st.basic() if s in free] if basic else []
    if kept and not level:                                      # a paper of these states alone would take another level: its input has to name this one
        then = Recipe(kept, '', st.basic())
        st.settled = (then.energy, then.pair) != (r.energy, r.pair)
        then = Recipe(judges(everyone, st.energy)[1], '', everyone)
        st.steady = (then.energy, then.pair) == (r.energy, r.pair)
    return left


def plural(energy):
    return re.sub('(energ|enthalp)y', r'\1ies', energy)


def minus(s, ref):
    return ' − '.join('(%s)' % x.label if ' + ' in x.label else x.label for x in (s, ref))


def remove_copies(st, drop):
    """Conformers that ended in the same minimum count once. The one with frequencies and the most energies stays."""
    kept = []
    for s in sorted((s for s in st.states if s.atoms and len(s.atoms) <= 200 and not s.typed),
                    key=lambda s: (s.core.dG is None, -len({level_key(j) for j in s.jobs}), natural(s.label))):
        twin = next((k for k in kept if same_energies(k, s) and same_shape(k.atoms, s.atoms)), None)
        if twin:
            drop(s, 'same structure as ' + twin.label)
        else:
            kept.append(s)


def same_energies(a, b):
    """Whether two structures agree at the levels that both have."""
    have = {level_key(j): j.E for j in a.jobs}
    off = [abs(have[level_key(j)] - j.E) for j in b.jobs if level_key(j) in have]
    return bool(off) and max(off) * EH_KCAL < .05


def cm(values):
    return ', '.join(('%.0f' % f).replace('-', '−') for f in values) + ' cm⁻¹'


def listed(words, most=6):
    words = list(words)
    if len(words) > most + 1:
        return ', '.join(words[:most]) + ' and %d more' % (len(words) - most)
    return words[0] if len(words) == 1 else ', '.join(words[:-1]) + ' and ' + words[-1]


def checks_of(st, basic):
    """What a careful reader would ask about."""
    if 2 * sum(modes_left(s) >= 3 for s in basic) >= len(basic) > 0:
        fixed = max(j.frozen for s in basic for j in s.jobs)
        yield 'The structures keep several imaginary modes (%s)%s. Entropies are not meaningful then%s.' % (
            ', '.join('%s %d' % (s.label, sum(f < 0 for f in s.freqs)) for s in basic), ' because %d atoms were held fixed' % fixed if fixed else '',
            ', so E + ZPE is reported' if st.energy == 'E0' else '')
    else:
        for s in basic:
            n = [f for f in s.freqs if f < 0]
            if s.ts and s.freqs and len(n) != 1:
                yield '%s has %d imaginary modes%s; a transition state has one.' % (s.label, len(n), ' (%s)' % cm(n) if n else '')
            elif not s.ts and n:
                yield '%s has %d imaginary mode%s (%s); a minimum has none.' % (s.label, len(n), 's' * (len(n) > 1), cm(n))
    for s in basic:
        if find_place(s.label).kind == 'ts' and not s.ts and not stand(s).kind and s.is_ts is None and not re.search(r'(?<![A-Za-z])Ts(?![A-Za-z\d])', s.label):          # tosyl
            yield '%s has no imaginary mode and was not optimised as a transition state, so it counts as a minimum.' % s.label
        opt = next((j for j in s.jobs if j.opt and j is not s.core), None)
        if opt and s.core.freq and level_key(opt) == level_key(s.core) and abs(opt.E - s.core.E) > 1e-5:
            yield '%s: the frequency job and the optimisation differ by %.1e hartree at the same level.' % (s.label, abs(opt.E - s.core.E))
        want = ((s.core.mult or 1) ** 2 - 1) / 4
        if s.core.s2 is not None and abs(s.core.s2 - want) > max(.1 * want, .1):
            yield '%s: <S²> is %.2f where %.2f is expected.' % (s.label, s.core.s2, want)
    temps = {round(s.core.T, 2) for s in basic if s.core.T}
    if len(temps) > 1:
        yield 'Frequency jobs use different temperatures: %s K.' % ', '.join('%g' % t for t in sorted(temps))
    if len(st.pressures) > 1:
        yield 'Frequency jobs use different pressures: %s atm.' % ' and '.join('%g' % x for x in st.pressures)
    r = st.recipe
    if r:
        used = [j for s in basic for j in s.jobs if level_key(j) in r.levels()]
        for prog in sorted({j.program for j in used}):
            v = sorted({j.version for j in used if j.program == prog and j.version})
            if len(v) > 1:
                yield 'More than one version of %s was used: %s.' % (prog, ', '.join(v))
        if r.energy and r.geom and r.geom[4] and not r.energy[4] and not r.pair:
            yield 'The structures were optimised in %s, but the %s energies are for the gas phase.' % (
                solvent_text(r.geom[4]), level_text(r.sample[r.energy]))
        plain = sorted({j.name for j in used if j.key in ('b3lyp', 'blyp', 'bp86', 'bp', 'pbe', 'pbe0', 'pbepbe', 'pbe1pbe', 'tpss', 'tpssh', 'camb3lyp', 'b3pw91', 'bhandhlyp')
                        and not j.disp})
        if plain and basic and max(len(s.atoms) for s in basic) > 10:
            yield '%s was used without a dispersion correction.' % listed(plain)
    if st.energy == 'G' and st.type != 'molecules':
        low = {id(s): quasi_harmonic(s.freqs, s.core.T) * UNITS[st.unit] for s in basic if s.freqs and s.core.T and not s.core.qrrho}
        ref = next((s for s in st.states if s.label == st.reference), None)
        if low and ref and not st.quasi_harmonic:
            def total(s):
                return sum(low.get(id(x), 0.) for x in s.parts or [s])
            change, who = max((abs(total(s) - total(ref)), s.label) for s in st.states)
            if change > .3 * UNITS[st.unit] / EH_KCAL:
                yield 'Soft modes: quasi-harmonic entropies would move the relative Gibbs energies by up to %.1f %s (%s).' % (change, st.unit, who)
        if any(s.parts for s in st.states) and len({len(s.parts) or 1 for s in st.states}) > 1 and st.standard_state == '1 atm':
            yield 'The number of molecules changes along the reaction. Gibbs energies refer to %s atm.' % ' or '.join('%g' % x for x in st.pressures)
    if st.type == 'conformers' and 1 < len(basic) and all(s.atoms and len(s.atoms) <= 150 and not s.typed for s in basic):
        flat = [s for s in basic if same_shape(s.atoms, s.atoms, True)]
        if flat:                                                # one conformer is its own mirror image, so the molecule is not chiral
            lone = [s.label for s in basic if s not in flat and s.weight == 1 and
                    not any(o is not s and abs(o.E - s.E) * EH_KCAL < .05 and same_shape(s.atoms, o.atoms, True) for o in basic)]
            if lone:
                yield 'The mirror image%s of %s %s not in the set, so %s counted once instead of twice.' % (
                    ('', listed(lone), 'is', 'it is') if len(lone) == 1 else ('s', listed(lone), 'are', 'they are'))


# ---------------------------------------------------------------- the input: a folder, a JSON file or a dict

SPEC_KEYS = ('title authors affiliation folder files sets states name type energy unit numbers_in temperature level reference standard_state '
             'quasi_harmonic tables plot x y error axis exclude left_out abstract introduction methods discussion conclusion acknowledgments output formats').split()
TABLE_KEYS = 'name file columns plot x y error axis'.split()
ENERGY_KEYS = 'E E0 H G dE dE0 dH dG'.split()
STATE_KEYS = ['label', 'files'] + ENERGY_KEYS + ['sum', 'degeneracy', 'ts']
SET_KEYS = 'name states type energy unit numbers_in temperature level reference standard_state quasi_harmonic'.split()
TEXTS = 'abstract introduction methods discussion conclusion acknowledgments'.split()
CHOICES = {'type': ('auto', 'reaction', 'conformers', 'isomers', 'molecules', 'single'), 'energy': ('auto',) + tuple(ENERGIES), 'standard_state': ('1 atm', '1 M'),
           'unit': tuple(UNITS), 'numbers_in': tuple(UNITS) + ('hartree',), 'plot': PLOTS}


class Project:
    """Everything read from one input."""

    def __init__(self, spec, base, source, text=''):
        self.spec, self.base, self.source, self.text = spec, base, source, text       # text: of the JSON file, if there was one
        self.sets, self.left, self.used, self.other, self.files = [], [], 0, 0, []
        self.rows = {}                                          # by state of the input: {key: place} of the numbers that come from a table
        self.tables, self.idle = [], []                         # figures from tables that hold no states; files with tables that nobody asked for
        self.outputs, self.made, self.notes = {}, [], []            # made: all files written


def check_keys(d, allowed, where):
    if not isinstance(d, dict):
        raise InputError('%s must be an object in braces { }.' % upper(where))
    for k in d:
        if k not in allowed and k != 'made by' and not k.startswith('//'):
            hint = [x for x in allowed if x.lower() == k.lower()] or difflib.get_close_matches(k, allowed, 1, .5)
            raise InputError('Unknown key "%s" in %s.%s' % (k, where, ' Did you mean "%s"?' % hint[0] if hint else ' Known keys: ' + ', '.join(allowed)))


def read_json(text, name):
    """JSON from text, or from bytes in any encoding JSON allows."""
    try:
        return json.loads(text)
    except UnicodeDecodeError:
        raise InputError('%s is not in UTF-8. Save it again with that encoding.' % name)
    except ValueError as e:
        raise InputError('%s is not valid JSON: %s, line %d, column %d.' % (name, e.msg, e.lineno, e.colno) if isinstance(e, json.JSONDecodeError) else str(e))


def unit_of(text):
    """'kJ/mol' for "kJ mol-1" or "kj", 'hartree' for "a.u.", nothing for what is no unit of energy."""
    word = re.sub('mol(e|1)$', 'mol', squash(text))
    return 'hartree' if word in ('hartree', 'hartrees', 'eh', 'ha', 'au') else next((x for x in UNITS if word in (squash(x), squash(x.split('/')[0]))), '')


def value(k, v, where):
    """A value of the input in the type its key wants."""
    def wrong(what):
        raise InputError('%s: "%s" must be %s, not %s.' % (upper(where), k, what, json.dumps(v, ensure_ascii=False)[:60]))

    if k in ENERGY_KEYS or k in ('temperature', 'degeneracy'):
        x, unit = v, ''
        if isinstance(v, str):                                  # "-4.2", "88.3 kJ/mol", "310 K"
            m = re.fullmatch(r'\s*([-+−]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+−]?\d+)?)\s*([A-Za-z].*)?', v.rstrip()) or wrong('a number')
            x, unit = float(m.group(1).replace('−', '-')), m.group(2) or ''
            if unit and k in ENERGY_KEYS:
                unit = unit_of(unit) or wrong('a number, alone or in ' + join(CHOICES['numbers_in'], ' or '))
            elif unit and (k, unit) != ('temperature', 'K'):
                wrong('a number')
        if isinstance(x, bool) or not isinstance(x, (int, float)) or not math.isfinite(x):
            wrong('a number')
        return Num(x, unit=unit) if k in ENERGY_KEYS else x if x > 0 else wrong('a number above zero')
    if k in CHOICES:                                            # "Reaction", "g", "kcal" and "1M" will do
        same = [x for x in CHOICES[k] if isinstance(v, str) and (squash(v) in (squash(x), squash(x.split('/')[0])) or k in ('unit', 'numbers_in') and unit_of(v) == x)]
        return same[0] if same else wrong('one of ' + ', '.join(CHOICES[k]))
    if k in ('quasi_harmonic', 'ts'):
        return v if isinstance(v, bool) else wrong('true or false')
    if k in ('x', 'y', 'error'):                                # columns: "PMF", 2, {"New name (unit)": "PMF"}, or a list of these for y and error
        many = [y for x in (v if isinstance(v, list) else [v]) for y in (x.items() if isinstance(x, dict) else [('', x)])]
        good = (many or k == 'error') and all(isinstance(x, str) and (x.strip() or k == 'error') or isinstance(x, int) and not isinstance(x, bool) for _, x in many) and (k != 'x' or len(many) < 3)
        return many if good else wrong('the heading of a column or its number' + (', or a list of two for a map' if k == 'x' else ', or a list of these'))
    if k == 'file':                                             # "pmf.csv", {"WT": "wt.csv", "K45A": "k45a.csv"}, or a list of these
        many = [y for x in (v if isinstance(v, list) else [v]) for y in (x.items() if isinstance(x, dict) else [('', x)])]
        return many if many and all(isinstance(x, str) and x.strip() for _, x in many) else wrong('the name of a file, or an object like {"WT": "wt.csv", "K45A": "k45a.csv"}')
    if k == 'columns':
        good = isinstance(v, dict) and v and all(isinstance(x, list) and all(y is None or isinstance(y, (str, int, float)) for y in x) for x in v.values())
        return v if good else wrong('an object like {"CV (Å)": [1.0, 1.5], "PMF (kcal/mol)": [0.0, 3.2]}')
    if k == 'left_out':
        return v if isinstance(v, dict) else wrong('an object in braces { }')
    if k == 'formats' and isinstance(v, str):
        return re.findall(r'\w+', v.lower())
    if k in ('files', 'exclude', 'sum', 'formats'):
        many = v if isinstance(v, list) else [v]
        return many if all(isinstance(x, str) for x in many) else wrong('a string or a list of strings')
    joint = ', ' if k in ('authors', 'affiliation') else '\n\n' if k in TEXTS else ''
    many = v if isinstance(v, list) and joint else [v]
    return joint.join(map(str, many)) if all(isinstance(x, (str, int, float)) and not isinstance(x, bool) for x in many) else wrong('a string')


def tidy(d, allowed, where, energy=''):
    """The input with every value in its type, and the short forms written out."""
    check_keys(d, allowed, where)
    out = {k: v if k.startswith('//') else value(k, v, where) for k, v in d.items() if v is not None and k not in ('states', 'sets', 'tables')}
    energy = out.get('energy') or energy
    for k, name in (('states', 'label'), ('sets', 'name'), ('tables', 'name')):
        v = d.get(k)
        if v is None:
            continue
        if isinstance(v, dict):                                 # {"R": 0, "TS": 20.5} or {"R": "r.log", "TS": "ts.log"}
            if any(isinstance(x, (int, float)) for x in v.values()) and energy not in ENERGIES:
                raise InputError('Say which energy the numbers are with "energy": "G", "H", "E0" (E + ZPE) or "E".')
            v = [dict({name: a}, **(x if isinstance(x, dict) else {energy: x} if isinstance(x, (int, float)) else {'file' if k == 'tables' else 'files': x})) for a, x in v.items()]
        if not isinstance(v, list):
            raise InputError('%s: "%s" must be a list in brackets [ ].' % (upper(where), k))
        out[k] = []
        for x in v:
            if isinstance(x, str) and k == 'states':            # the name of a structure in the folder
                out[k].append(x)
                continue
            called = '%s "%s"' % (k[:-1], x[name]) if isinstance(x, dict) and x.get(name) else 'a ' + k[:-1]
            out[k].append(tidy(x, {'states': STATE_KEYS, 'sets': SET_KEYS, 'tables': TABLE_KEYS}[k], called, energy))
            if k == 'states' and not out[k][-1].get('label', '').strip():
                raise InputError('A state has %s: %s' % ('an empty label' if 'label' in x else 'no "label"', json.dumps(x, ensure_ascii=False)[:80]))
            if k == 'tables' and ('file' in out[k][-1]) == ('columns' in out[k][-1]):
                raise InputError('%s needs a "file" or "columns"%s.' % (upper(called), ', not both' * ('file' in out[k][-1])))
    return out


def typed_numbers(spec, text, path):
    """Give the numbers typed into the input a source line of their own, and the unit they are in."""
    pos = 0
    for g in spec.get('sets') or [spec]:
        rows, free = [x for x in g.get('states', ()) if isinstance(x, dict)], {}
        for x in rows:
            for k, v in x.items():
                if k in ENERGY_KEYS:
                    src = Src(path, 0, '"%s": %s' % (k, '"%s %s"' % (plain_number(v), v.unit) if v.unit else plain_number(v)))
                    m = re.compile(r'(?:"%s"|%s)\s*:\s*' % (k, re.escape(json.dumps(x['label'], ensure_ascii=False)))).search(text, pos) if text else None
                    if m:
                        pos, a = m.end(), text.rfind('\n', 0, m.start()) + 1
                        src = Src(path, text.count('\n', 0, m.start()) + 1, text[a:(text.find('\n', a) + 1 or len(text) + 1) - 1].strip())
                    x[k] = Num(v, src, unit=v.unit)
                    if not v.unit:
                        free.setdefault(k, []).append(x[k])
        guess_units(g, spec, free)


def guess_units(g, spec, free):
    """Units for numbers that came without: {key: numbers} of one set. Returns the unit of relative numbers, and whether some were read in it."""
    said = g.get('numbers_in') or spec.get('numbers_in')
    unit = said or g.get('unit') or spec.get('unit') or 'kcal/mol'
    below = {k: v for k, v in free.items() if k in ENERGIES and max(v) < 0 and not said}
    large = {k for k, v in below.items() if min(v) <= -5}
    exact = max([len(plain_number(x).rpartition('.')[2]) for v in below.values() for x in v if x % 1] or [0])
    total = large if exact > 3 else set()                       # total energies in hartree are negative and have many decimals
    if set(below) - total and (exact > 3 or exact == 3 and large):
        g['doubt'] = 'The numbers typed in are negative and were read as relative energies in %s. If they are total energies, say "numbers_in": "hartree".' % unit
    for k, v in free.items():
        for x in v:
            x.unit = 'hartree' if k in total else unit
    return unit, not said and bool(set(free) - total)


def take_rows(g, spec, p, sheets):
    """A set of the input with the numbers of the rows that its states name: 'energies.csv#3' is line 3, 'energies.csv' the row with the name of the state."""
    states, free, unsure, known, bare_ = [], {}, [], {}, lambda name: re.sub(r'[\W_]', '', name.lower())
    for x in g.get('states', ()):
        rest, x = [], x if isinstance(x, str) else dict(x)
        for name in x.get('files', ()) if isinstance(x, dict) else ():
            full = os.path.normpath(os.path.join(p.root, name))
            t = sheets.get(full if os.path.isfile(full) else file_of(full))
            if not t:
                rest.append(name)
                continue
            line = int(full.rpartition('#')[2]) if full not in sheets else 0
            t = next((x for x in t.more if line in x.at), t)
            if t.place not in known:                            # the first row of every line and every name
                names, energies, _ = states_of(t, 'any') or ((), {}, '')
                known[t.place] = energies, dict(list(zip(map(bare_, names), range(len(names))))[::-1] + list(zip(t.at, range(len(t.at))))[::-1])
            energies, rows = known[t.place]
            hit = rows.get(line or bare_(x['label']))
            typed = {k.lstrip('d') for k in x if k in ENERGY_KEYS}
            found = {k: t.num(c, hit) for k, c in energies.items() if hit is not None and c.values[hit] is not None}
            if not found:
                raise InputError('%s: %s has no %s.' % (x['label'], os.path.basename(t.path), 'numbers in line %d' % line if line or hit is not None else 'row called "%s"' % x['label']))
            for k, v in found.items():
                if k.lstrip('d') not in typed:                  # a number next to it takes its place
                    x[k] = v
                    p.rows.setdefault(id(x), {})[k] = '%s#%d' % (t.path, t.at[hit])
                    if not v.unit:
                        free.setdefault(k, []).append(v)
                        unsure += [t] * (t not in unsure)
        if isinstance(x, dict) and 'files' in x:
            x['files'] = rest
            if not rest:
                del x['files']
        states.append(x)
    g = dict(g, states=states) if 'states' in g else g
    if free:
        unit, guessed = guess_units(g, spec, free)
        if guessed and 'doubt' not in g:
            g['doubt'] = '%s names no unit, so the numbers were read as %s. If that is wrong, write the unit into the heading of the column, as in "G (kJ/mol)".' % (listed(os.path.basename(t.path) for t in unsure), unit)
    return g


def ordinary(x):
    """What Python programs hand over: columns from numpy and pandas, paths."""
    if hasattr(x, 'to_dict') and hasattr(x, 'columns'):
        return x.to_dict('list')
    return x.tolist() if hasattr(x, 'tolist') else str(x)


def plain_number(x):
    return re.sub(r'\.0$', '', repr(float(x)))


def load(source, reader=None, **options):
    """Read a folder, a JSON file or a dict and work everything out."""
    text, base, name = '', os.getcwd(), 'the input'
    if isinstance(source, dict):
        spec = json.loads(json.dumps(source, default=ordinary))
    elif not isinstance(source, (str, os.PathLike)):
        raise InputError('The input must be an object in braces { }.')
    elif os.path.isdir(source):
        spec = {'folder': os.path.abspath(source)}
    elif not os.path.exists(source):
        raise InputError('Not found: %s' % source)
    elif str(source).lower().endswith('.json'):
        name, base = os.path.basename(source), os.path.dirname(os.path.abspath(source))
        with open(source, 'rb') as f:
            text = f.read()
        spec = read_json(text, name)
        text = text.decode(json.detect_encoding(text))
    else:
        spec = {'files': [os.path.abspath(source)]}
    options = tidy(options, SPEC_KEYS, 'the options')
    spec = tidy(spec, SPEC_KEYS, name, options.get('energy'))
    if spec.pop(TITLE, None) == spec.get('title'):
        spec.pop('title', None)
    for d in spec.get('tables', ()):
        if d.pop(NAME, None) == d.get('name'):
            d.pop('name', None)
    if options.get('output'):
        options['output'] = os.path.abspath(options['output'])
    if 'numbers_in' in options:
        spec['numbers_in'] = options['numbers_in']
        for g in spec.get('sets', ()):
            g.pop('numbers_in', None)
    typed_numbers(spec, text, os.path.abspath(source) if text else 'input')        # in the unit of the file, whatever unit is asked for now
    for k, v in options.items():                                # what is asked for now wins over what the file says
        spec[k] = v
        for g in spec.get('sets', []) + spec.get('tables', []):
            if k not in ('name', 'states'):
                g.pop(k, None)
    for f in spec.get('formats') or ():
        if f not in FORMATS:
            raise InputError('The format "%s" is not possible. Use some of: %s' % (f, ', '.join(FORMATS)))
    p = Project(spec, base, source, text)
    build(p, reader or Reader())
    return p


def matching(files, patterns, root):
    """The files that names, folders or patterns from the input point at. Without files, those on the disk. 'a.log#2' is the second job in a.log."""
    out = []
    for g in [patterns] if isinstance(patterns, str) else patterns:
        full = os.path.normpath(os.path.join(root, g))
        if files is None and not os.path.isfile(full):
            full = file_of(full)
        top = full
        while not os.path.isdir(top) and os.path.dirname(top) != top:
            top = os.path.dirname(top)
        pattern = glob.escape(top) + full[len(top):]            # signs like [ are part of a name if the folder exists
        there = files if files is not None else [full] if os.path.isfile(full) else files_below(top)
        out += [f for f in there if (full in (f, file_of(f)) or fnmatch.fnmatch(f, pattern) or fnmatch.fnmatch(file_of(f), pattern) or f.startswith(full + os.sep)) and f not in out]
    return out


def file_of(place):
    return re.sub(r'#\d+$', '', place)


def build(p, reader):
    spec = p.spec
    root = os.path.normpath(os.path.join(p.base, spec['folder'])) if 'folder' in spec else p.base
    if 'folder' in spec and not os.path.isdir(root):
        raise InputError('Folder not found: %s' % root)
    p.root = root
    listed_ = spec.get('sets') or ([dict({k: spec[k] for k in SET_KEYS + ['doubt'] if k in spec and k != 'name'}, name=spec.get('name', ''))] if spec.get('states') else [])
    listed_ = [dict({k: spec[k] for k in SET_KEYS if k in spec and k not in ('name', 'states', 'reference')}, **g) for g in listed_]
    wanted = [x for g in listed_ for x in g.get('states', ())]
    closed = []
    if 'folder' in spec:
        p.files = files_below(root, closed)
    figures_ = [dict({k: spec[k] for k in TABLE_KEYS if k in spec and k not in ('name', 'file', 'columns')}, **d) for d in spec.get('tables', ())]
    line_in = lambda g: int((re.search(r'#(\d+)$', g) or [0, 0])[1])          # 'pmf.txt#20' is the table in pmf.txt that line 20 belongs to
    named, lines_ = set(), {}                                   # files that are asked for by name, or by the end of it; the lines of tables in them, 0 for the whole file
    if 'files' in spec:
        for g in spec['files']:
            hit = matching(None, g, root)
            if not hit:
                raise InputError('No file matches "%s".' % g)
            p.files += [f for f in hit if f not in p.files]
            for f in hit:
                lines_.setdefault(f, set()).add(0 if os.path.isfile(os.path.join(root, g)) else line_in(g))
            named |= set(hit) if re.search(r'\.\w+$|^[^*?]+$', os.path.basename(g)) and hit != files_below(os.path.join(root, g)) else set()
        if 'folder' not in spec and p.files:
            p.root = root = os.path.commonpath([os.path.dirname(f) for f in p.files])
    if not p.files:                                             # states may point at files directly
        for x in wanted:
            for g in x.get('files', ()) if isinstance(x, dict) else ():
                hit = matching(None, g, root)
                if not hit:
                    raise InputError('%s: no file matches "%s".' % (x['label'], g))
                p.files += [f for f in hit if f not in p.files]
    for d in figures_:                                          # and so may tables
        found = []
        for name, g in d.get('file', ()):
            hit = [f for f in matching(None, g, root) if os.path.isfile(f)]
            if not hit:
                raise InputError('No file matches "%s".' % g)
            found += [(name if len(hit) == 1 else '', f, 0 if os.path.isfile(os.path.join(root, g)) else line_in(g)) for f in hit]
        d['file'] = found
        p.files += [f for f in dict.fromkeys(f for _, f, _ in found) if f not in p.files]
        named |= {f for _, f, _ in found}
    if not p.files and not figures_ and not any(isinstance(x, dict) and set(x) & set(ENERGY_KEYS) for x in wanted):
        raise InputError('Nothing to read: give a "folder", or "states" with numbers.' if 'folder' not in spec else 'The folder %s is empty.' % root)

    out = matching(p.files, spec.get('exclude', ()), root)
    p.left = [Left(f, 'excluded by the input', None) for f in out] + [Left(e.filename, 'cannot be opened (%s)' % e.strerror, None) for e in closed]
    jobs, sheets, bad, maybe, reader.done, reader.total = [], {}, {}, [], 0, len(p.files)
    named |= {f for x in wanted if isinstance(x, dict) for g in x.get('files', ()) for f in matching(p.files, [g, file_of(g)], root)}
    loose = []
    for f in p.files:
        got = None if f in out else reader(f)
        if got is not None:
            jobs += got[0]
            p.left += got[1]
        elif f not in out:
            (loose if f in named or TABLE.search(f) else maybe).append(f)
    others = loose + maybe
    if jobs or listed_ or figures_ or named & set(loose):       # there is enough to write about, so the others wait until somebody asks for them
        p.idle = [f for f in loose if f not in named]
        loose = [f for f in loose if f in named]
    elif not loose:                                             # at last a look at files that may be anything
        loose = [f for f in maybe if re.search(r'(?i)\.(dat|txt|out)(\.gz)?$', f)]
    extra = [f for f in loose if f not in named][MOST_FILES:]
    for f in loose:
        try:
            if f not in extra:
                sheets[f] = reader.table(f)
        except InputError as e:
            bad[f] = str(e)
    p.idle += extra
    listed_ = [take_rows(g, spec, p, sheets) for g in listed_]
    wanted = [x for g in listed_ for x in g.get('states', ())]

    own, taken = {}, set()                                      # the structures of the entries that name their files
    for x, level in [(x, g.get('level', '')) for g in listed_ for x in g.get('states', ())]:
        if isinstance(x, dict) and 'files' in x:
            mine = matching([j.place for j in jobs], x['files'], root)
            found, left = group_jobs([j for j in jobs if j.place in mine], root, x['label'], level)
            if not found:
                why = next((l.why for l in p.left if l.file in matching([l.file], x['files'], root)), 'no output matches %s' % json.dumps(x['files']))
                raise InputError('%s: %s.' % (x['label'], why))
            if len(found) > 1:
                raise InputError('%s: the files hold different structures: %s. Name the one you mean, such as "%s".' % (x['label'], ', '.join(
                    '%s (%s, charge %d, multiplicity %d)' % (os.path.basename(s.core.place), s.core.formula, s.core.charge or 0, s.core.mult or 1) for s in found),
                    os.path.basename(found[0].core.place)))
            own[id(x)] = found[0]
            p.left += left
            taken |= set(mine)
    pools = {}                                                  # by the level asked for
    if not own or any(isinstance(x, str) or not set(x) & {'files', 'sum', *ENERGY_KEYS} for x in wanted):
        for level in dict.fromkeys(g.get('level', '') for g in listed_ or [spec]):
            pools[level], left = group_jobs([j for j in jobs if j.place not in taken], root, wanted=level)
            p.left += left
    pool = [s for v in pools.values() for s in v]
    known = {os.path.normpath(os.path.join(root, k)): v for k, v in (spec.get('left_out') or {}).items()}

    if listed_ or figures_ and spec.get('sets') == []:
        p.sets = [listed_set(g, list(own.values()) + pools.get(g.get('level', ''), []), own, p) for g in listed_]
        for g in p.sets:                                        # what is to be said about the tables that the numbers come from
            places = {x for s in g.states for x in s.rows.values()}
            g.checks += [c for f, first in sheets.items() for t in [first] + first.more if any('%s#%d' % (f, n) in places for n in t.at) for c in t.notes]
        now = {g.energy for g in p.sets}                        # that something lacks another energy is no reason
        past = set() if 'auto' in now else {v for k, v in MISSING.items() if k not in now}
        known = {k: v for k, v in known.items() if v not in past}
        used = {j.place for g in p.sets for s in g.basic() for j in s.jobs}
        idle = {j.place for s in pool for j in s.jobs} - used
        p.left = [l for l in p.left if l.file not in idle]
        said = {l.file for l in p.left} | used
        p.left += [Left(f, known.get(f) or known.get(file_of(f)) or 'not in the list of states', None) for f in dict.fromkeys(j.place for j in jobs) if f not in said]
    else:
        p.sets, left = make_sets(pool)
        p.left += left
        p.sets.sort(key=lambda g: natural(g.name))

    for n, d in enumerate(figures_):
        if 'columns' in d:
            p.tables.append(plot_of(typed_table(d, p, sum('columns' in x for x in figures_[:n])), d))
            continue
        for _, f, _ in d['file']:
            if f not in sheets:
                raise InputError(bad.get(f) or '%s is an output of a program and no table.' % os.path.basename(f))
        plots = [plot_of(sheets[f].with_line(n), d) for _, f, n in d['file']]
        names_ = [a or b for (a, *_), b in zip(d['file'], told_apart(plots, root))]
        p.tables.append(plots[0] if len(plots) == 1 else one_figure(plots, names_, d))
    rows, plots, shown = {v for x in p.rows.values() for v in x.values()}, [], {t.place for x in p.tables for t in x.sheets}
    for f, t in [(f, t) for f, first in sheets.items() for t in [first] + first.more]:          # tables that no state and no figure of the input names
        kind, first, asked = spec.get('type', ''), sheets[f], lines_.get(f, set())
        used = {x.place: any('%s#%d' % (f, n) in rows for n in x.at) for x in [first] + first.more}
        others_ = any(used.values()) or bool(shown & set(used))
        if used[t.place]:
            p.left += [Left(x, known.get(x) or 'not in the list of states', None) for x in ('%s#%d' % (f, n) for n in t.at) if x not in rows]
            continue
        if t.place in shown:
            continue
        if not (any(n and first.with_line(n) is t for n in asked) or (0 in asked or not asked) and (t is first and 0 in asked if others_ else not t.spare)):
            p.idle.append(t.place)
            continue
        found = states_of(t, '' if kind == 'auto' else kind) if not set(spec) & {'plot', 'x', 'y'} else None
        if found:
            d, left = set_of(t, *found)
            d = take_rows(dict(d, **{k: spec[k] for k in SET_KEYS if k in spec and k not in ('name', 'states', 'reference')}), spec, p, sheets)
            g = listed_set(d, [], own, p)
            starts = [find_place(s.label).kind == 'start' for s in g.states]
            g.fixed = starts[0] or True not in starts
            g.checks += t.notes
            more = [c.name for c in t.columns[1:] if c not in found[1].values()]
            if more:
                g.checks.append('The column%s %s of %s %s not in this paper.' % ('s' * (len(more) > 1), listed(more), os.path.basename(f), 'are' if len(more) > 1 else 'is'))
            p.sets.append(g)
            p.left += left
            continue
        try:
            plots.append(plot_of(t, {k: spec[k] for k in TABLE_KEYS if k in spec and k not in ('name', 'file', 'columns')}))
        except InputError:
            if t is first or t.place in asked:
                raise
            p.idle.append(t.place)                              # it has no such columns
    plots = compared(plots, root)
    extra = [x for x in plots if not all(t.path in named for t in x.sheets)][MOST:]
    p.idle += [t.place for x in extra for t in x.sheets]
    p.tables += [x for x in plots if x not in extra]
    for name in [x for x, n in Counter(t.name for t in p.tables).items() if n > 1]:          # a reader must see which is which
        alike = [t for t in p.tables if t.name == name and t.found and len(t.sheets) == 1]
        more = told_apart(alike, root)
        for t, x in zip(alike, more):
            t.name += ', ' + x if more.count(x) == 1 else ''
    p.other = len([f for f in others if f not in sheets])

    zero = spec.get('reference')
    if zero and not any(same_name(s.label, zero) for g in p.sets for s in g.states):
        raise InputError('The reference "%s" is not one of the states: %s' % (zero, ', '.join(s.label for g in p.sets for s in g.states)))
    without = []
    for g in p.sets:
        if zero and 'reference' not in g.given and any(same_name(s.label, zero) for s in g.states):
            g.reference = zero
        for k in ('type', 'energy', 'unit', 'standard_state', 'quasi_harmonic'):
            if spec.get(k) and k not in g.given:
                setattr(g, k, spec[k])
        if spec.get('temperature') and g.T is None:
            g.T = float(spec['temperature'])
        g.checks += [c for s in g.basic() for c in s.checks]
        g.wanted = g.wanted or spec.get('level', '')
        for s in g.basic():
            s.files = list(dict.fromkeys(j.place for j in s.jobs))
        try:
            p.left += evaluate(g, g.wanted)
        except NoLevel as e:                                    # another set may have it
            if 'level' in g.given and g.wanted != spec.get('level') or len(p.sets) == 1:
                raise
            without.append((g, e))
            continue
        for level in dict.fromkeys(x for s in g.basic() for x in s.others):
            g.checks.append('Structures were also optimised at %s (%s). Ask for that level to see them.' % (level, listed(s.label for s in g.basic() if level in s.others)))
    if without and len(without) == len(p.sets):
        raise NoLevel(without[0][0].wanted, set().union(*(e.levels for _, e in without)))
    for g, _ in without:
        p.sets.remove(g)
        p.left += [Left(j.place, 'no energy at ' + g.wanted, None) for s in g.basic() for j in s.jobs]
    p.sets = [g for g in p.sets if g.states]
    if bad and not p.sets and not p.tables and not p.left and named:
        raise InputError(next(iter(bad.values())))
    p.left += [Left(f, re.sub('^(is|holds) ', '', why[len(os.path.basename(f)) + 1:].rstrip('.').replace('. Save', ': save')), None) for f, why in bad.items() if f in named]
    if not p.sets and not p.tables and not p.left:
        raise InputError('%s in %s is %s output of Gaussian, ORCA, NWChem, Psi4, QUICK or xTB.' % (
            ('The one file', root, 'neither a table nor an') if len(p.files) == 1 else ('None of the %d files' % len(p.files), root, 'a table or an')))
    if not p.sets and not p.tables:
        raise InputError('No finished calculation found in %s. Left out: %s' % (root, '; '.join('%s (%s)' % (os.path.basename(l.file), l.why) for l in p.left[:5])))
    for g in p.sets:                                            # single points nobody asked for
        if g.recipe:
            for s in g.basic():
                for j in s.jobs[:]:
                    if level_key(j) not in g.recipe.levels() and not j.opt:
                        s.jobs.remove(j)
                        p.left.append(Left(j.place, 'level not used (%s)' % level_text(j), None))
    used = {j.place for g in p.sets for s in g.basic() for j in s.jobs}
    p.used = len({file_of(f) for f in used})
    p.left += [Left(f, 'not needed for the paper', None) for f in dict.fromkeys(j.place for j in jobs) if f not in used | {l.file for l in p.left}]
    rows, places = {l.file: l for l in reversed(p.left) if l.file not in used}, {}
    for f in dict.fromkeys(j.place for j in jobs):
        places.setdefault(file_of(f), []).append(f)
    for f, v in places.items():                                 # a file left out as a whole is one row
        if len(v) > 1 and len({rows[x].why if x in rows else '' for x in v}) == 1 and v[0] in rows:
            rows[f] = Left(f, rows[v[0]].why, None)
            for x in v:
                del rows[x]
    p.left = sorted(rows.values(), key=lambda l: natural(l.file))


def listed_set(d, pool, own, p):
    """A set whose states are named in the input. pool: all structures found, own: those that belong to one entry of the input."""
    twice = [k for k, n in Counter(x['label'] if isinstance(x, dict) else x for x in d.get('states', ())).items() if n > 1]
    if twice:
        raise InputError('Two states are called "%s".' % twice[0])
    g = Set(d.get('name') or '', [])
    g.fixed, g.found, g.given, g.remarks = True, ORDER in d, [k for k in d if k not in ('states', 'name', 'doubt')], remarks(d)
    g.checks += [d['doubt']] if 'doubt' in d else []
    for k in ('type', 'energy', 'unit', 'reference', 'standard_state', 'quasi_harmonic'):
        if d.get(k):
            setattr(g, k, d[k])
    g.T, g.wanted, g.numbers_in = float(d['temperature']) if d.get('temperature') else None, d.get('level', ''), d.get('numbers_in', '')
    made, summed, rows = {}, set(), [x if isinstance(x, dict) else {'label': x} for x in d.get('states', ())]
    total = {a for a in ENERGIES if all(x[a] < 0 and x[a].unit == 'hartree' for x in rows if a in x)}
    for x in rows:
        s, numbers = own.get(id(x)), {k: v for k, v in x.items() if k in ENERGY_KEYS}
        for a, b in [('sum', k) for k in x if k == 'files' or k in numbers] * ('sum' in x) + [(a, 'd' + a) for a in ENERGIES if a in x and 'd' + a in x]:
            raise InputError('%s: "%s" and "%s" cannot stand together.' % (x['label'], a, b))
        if 'sum' not in x and not s and not numbers:            # only a name: a structure that was found
            hits = [s for s in pool if s.label == x['label']] or [s for s in pool if same_name(s.label, x['label'])]
            if len(hits) > 1:
                raise InputError('Several states are called "%s" (%s). Say which one with "files".' % (x['label'], ', '.join(relative_path(s.core.place, p.root) for s in hits)))
            if not hits:
                paths = ((l, relative_path(l.file, p.root)) for l in p.left)
                why = next((' (%s: %s)' % (f, l.why) for l, f in paths if any(same_name(re.sub(ENDING, '', y), x['label']) for y in f.split('/'))), '')
                raise InputError('No state is called "%s"%s. Found: %s' % (x['label'], why, listed(s.label for s in pool)) if pool else
                                 'State "%s" has no number and no "files".' % x['label'])
            s = hits[0]
        s = s.again(x['label']) if s else State(x['label'])
        s.numbers, s.remarks, s.rows = numbers, remarks(x), p.rows.get(id(x), {})
        for k, v in numbers.items():
            a = k.lstrip('d')
            if k[0] == 'd' or a not in total:
                s.counted.add(a)
            s.typed[a] = Num(v / UNITS.get(v.unit, 1), v.src, 'typed in') if a in s.counted else v
        s.weight, s.is_ts = x.get('degeneracy', 1), x.get('ts')
        for name in x.get('sum', ()):
            if name not in made:
                raise InputError('%s: "%s" must be listed before the sum that uses it.' % (x['label'], name))
            s.parts += made[name].parts or [made[name]]
            summed.add(name)
        made[s.label] = s
        g.states.append(s)
    g.states = [s for s in g.states if s.label not in summed]
    return g


# ---------------------------------------------------------------- figures: SVG, sizes in points

INK, GREY, HAIR = '#191919', '#666666', '#c2c2c2'
SERIES = ('#257de0', '#f47230', '#00b894')                 # can be told apart with any kind of colour vision
SOFT = ('#9dc8f7', '#f9b797', '#7fdbc9')
NARROW, WIDE = 241, 499                                     # one and two columns of a journal page
SYMBOL = {'E': 'ΔE', 'E0': 'Δ(E + ZPE)', 'H': 'ΔH', 'G': 'ΔG'}

Figure = namedtuple('Figure', 'kind svg wide')


class Marks(list):
    """Numbers shown in the paper. mark() leaves a tag around the text, so that a renderer can link it to its source."""

    def mark(self, num, text):
        if not isinstance(num, Num) or not (num.src or num.parts):
            return text
        self.append(num)
        return '\x01%d\x03%s\x02' % (len(self) - 1, text)


TAG = re.compile('\x01(\\d+)\x03([^\x02]*)\x02')


def plain(s):
    return TAG.sub(r'\2', s)


def show(x, digits=1):
    """A number the way it is printed: a true minus sign, and no '-0.0'."""
    s = '%.*f' % (digits, x)
    return s.lstrip('-') if not float(s) else s.replace('-', '−')


def esc(s):
    return TAG.sub(r'<tspan data-k="\1">\2</tspan>', html.escape(s, False))


def is_wide(c):
    return unicodedata.east_asian_width(c) in 'WF'


def text_width(s, size):
    return size * sum(.3 if c in "iljtfrI.,:;'|!()[] -" else .85 if c in 'mwMW@%' else .69 if c.isupper() else 1. if is_wide(c) or c == '…' else .55 for c in plain(s))


def cut_text(s, size, most):
    """A name in the room there is."""
    if text_width(s, size) > most:
        while text_width(s[:len(s) // 2], size) > most:
            s = s[:len(s) // 2]
        while s and text_width(s + '…', size) > most:
            s = s[:-1]
        s = s.rstrip() + '…'
    return s


def wrap(s, size, most):
    """Break a label at spaces and hyphens."""
    lines = ['']
    for w in re.findall(r'[^\s\-]+-?|\s+', s):
        if lines[-1] and text_width(lines[-1] + w.rstrip(), size) > most:
            lines.append('')
        lines[-1] += w if lines[-1] or w.strip() else ''
    return [x.strip() for x in lines if x.strip()]


def words(x, y, s, size=7.5, anchor='middle', extra=''):
    return '<text x="%.1f" y="%.1f" font-size="%g" text-anchor="%s"%s>%s</text>' % (x, y, size, anchor, ' ' + extra if extra else '', esc(s))


def line(x1, y1, x2, y2, colour=INK, width=.75, extra=''):
    return '<line x1="%.1f" y1="%.1f" x2="%.1f" y2="%.1f" stroke="%s" stroke-width="%g"%s/>' % (x1, y1, x2, y2, colour, width, ' ' + extra if extra else '')


def svg(w, h, body):
    return ('<svg xmlns="http://www.w3.org/2000/svg" width="%gpt" height="%.0fpt" viewBox="0 0 %g %.0f" font-family="Arial, Helvetica, sans-serif" '
            'fill="%s">%s</svg>' % (w, h, w, h, INK, ''.join(body)))


def ticks(lo, hi, most=6, unit=''):
    step = 10 ** math.floor(math.log10((hi - lo) / most))
    by = next(k for k in (1, 2, 2.5, 5, 10) if (hi - lo) / (k * step) <= most)
    if unit == '°' and 10 < hi - lo <= 720:                     # parts of a turn
        step, by = 1., next(k for k in (5, 10, 15, 30, 45, 60, 90, 180) if (hi - lo) / k <= most)
    step *= by
    k = math.ceil(lo / step - 1e-9)
    out = []
    while k * step <= hi + 1e-9 * step:
        out.append(k * step)
        k += 1
    return out, max(0, -math.floor(math.log10(step) + 1e-9)) + (by == 2.5 and step < 10)


def y_axis(x, top, bottom, lo, hi, title, scale, at=8, unit='', names=()):
    """names: what stands at 0, 1, 2 ..., if these are no numbers of the axis."""
    out, (values, digits) = [line(x, top, x, bottom, INK)], (range(len(names)), 0) if names else ticks(lo, hi, unit=unit)
    for v in values:
        out += [line(x - 3, scale(v), x, scale(v), INK), words(x - 5, scale(v) + 2.6, names[v] if names else show(v, digits), 7.5, 'end')]
    mid = (top + bottom) / 2
    return out + ([words(at, mid, title, 8, extra='transform="rotate(-90 %g %.1f)"' % (at, mid))] if title else [])


def x_axis(y, left, right, lo, hi, title, scale, unit='', names=()):
    out, (values, digits) = [line(left, y, right, y, INK)], (range(len(names)), 0) if names else ticks(lo, hi, 6 if right - left > 120 else 4, unit)
    said = lambda v: names[v] if names else show(v, digits)
    if len(values) > 1:                                         # as many numbers as there is room for
        wide = max(text_width(said(v), 7.5) for v in values) + 4
        values = values[::next(n for n in range(1, len(values) + 1) if n * (scale(values[1]) - scale(values[0])) > wide or n == len(values))]
    for v in values:
        half, at = text_width(said(v), 7.5) / 2, scale(v)
        out += [line(at, y, at, y + 3, INK), words(min(max(at, half), right + 5 - half), y + 11, said(v))]
    return out + ([words((left + right) / 2, y + 22, title, 8)] if title else [])


def draw_profile(st, marks):
    """Energy levels along the reaction, joined by lines; one colour per pathway."""
    paths = st.paths()
    many = 1 < len(paths) <= len(SERIES)                       # more pathways than colours are told apart by the names at the levels
    place, cols = {id(s): s.label for s in st.states}, []
    if len(paths) > 1:
        at, ways = {id(s): stand(s) for s in st.states}, [v for v, _ in paths]
        place = {k: p.word[:-1] if p.letter and p.letter in ways and not p.rest else p.word for k, p in at.items()}
    crowd = Counter(place.values())
    legend = many and 2 in crowd.values()
    for c in dict.fromkeys(place[id(s)] for s in st.states):       # more than two states at one place stand next to each other
        here = list(dict.fromkeys(id(s) for s in [s for _, x in paths for s in x] + st.states if place[id(s)] == c))
        cols += [here] if len(here) < 3 else [[k] for k in here]
    W, left = NARROW if len(cols) <= 5 else WIDE, 36
    slot = (W - left - 4) / len(cols)
    half, size = min(.31 * slot, 17), 7.5 if slot > 36 else 6.5 if slot > 26 else 5.5
    lines = {id(s): wrap(place[id(s)] if legend and crowd[place[id(s)]] < 3 else s.label, size, slot * .98) for s in st.states}
    room = 6 + size * (1.15 + 1.1 * max(map(len, lines.values())))
    lo, hi = min(s.dE for s in st.states), max(s.dE for s in st.states)
    lo, hi = (lo - 1, hi + 1) if hi - lo < 1e-6 else (lo, hi)
    top = 18 if legend else 4
    H = top + (150 if W == NARROW else 170) + 4
    a, b = top + room, H - 4 - room                      # pixels of the highest and the lowest level

    def y(v):
        return b - (v - lo) / (hi - lo) * (b - a)

    per = (hi - lo) / (b - a)
    x = {k: left + slot * (n + .5) for n, c in enumerate(cols) for k in c}
    out = y_axis(left, top, H - 4, lo - room * per, hi + room * per, '%s (%s)' % (SYMBOL[st.energy], st.unit), y)
    colours, joins = {}, {}
    for n, (name, states) in enumerate(paths):
        c = SERIES[n] if len(paths) == 1 or many and name else INK
        for p, q in zip(states, states[1:]):                       # what two pathways share is grey
            joins[id(p), id(q)] = p, q, HAIR if (id(p), id(q)) in joins or c == INK else SOFT[n]
        for s in states:
            colours[id(s)] = INK if id(s) in colours else c
    out += [line(x[id(p)] + half, y(p.dE), x[id(q)] - half, y(q.dE), c, 1) for p, q, c in joins.values()]
    levels = [line(x[id(s)] - half, y(s.dE), x[id(s)] + half, y(s.dE), colours.get(id(s), INK), 2.4, 'stroke-linecap="round"') for s in st.states]
    written = []
    for c in cols:
        here = sorted((s for s in st.states if id(s) in c), key=lambda s: -s.dE)
        for k, s in enumerate(here):
            near = [t.dE for _, p in paths for m, t in enumerate(p) if (m and p[m - 1] is s) or (m + 1 < len(p) and p[m + 1] is s)]
            up = k == 0 if len(here) > 1 else s.ts or bool(near) and s.dE > sum(near) / len(near)
            names, value = lines[id(s)], marks.mark(s.dE, show(s.dE, 1 if st.unit != 'eV' else 2))
            wide, high = max(text_width(w, size) for w in names + [plain(value)]) * 1.08, size * (.9 + 1.1 * len(names))
            if len(paths) > 1:                                  # white behind the text, over the lines of other pathways
                out.append('<rect x="%.1f" y="%.1f" width="%.1f" height="%.1f" fill="#fff"/>' % (x[id(s)] - wide / 2, y(s.dE) - 3 - high if up else y(s.dE) + 3, wide, high))
            written.append(words(x[id(s)], y(s.dE) + (-4 if up else 2 + size), value, size))
            for m, w in enumerate(reversed(names) if up else names, 1):
                written.append(words(x[id(s)], y(s.dE) + (-4 - size * 1.1 * m if up else 2 + size * (1 + 1.1 * m)), w, size, extra='font-weight="bold"'))
    out += levels + written
    if legend:
        at = left + 8
        for n, (name, _) in enumerate(paths):
            out += [line(at, 7, at + 12, 7, SERIES[n] if name else INK, 2.4, 'stroke-linecap="round"'), words(at + 17, 9.6, name or 'main', 7.5, 'start')]
            at += 30 + text_width(name or 'main', 7.5)
    return Figure('profile', svg(W, H, out), W == WIDE)


def draw_conformers(st, marks, most=25):
    """Relative energy, and population if there is one, one row for each conformer."""
    rows, shares = st.states[:most], st.type == 'conformers'
    step, size = 13 if len(rows) <= 12 else 11, 7.5
    first = max(8, min(84, max(text_width(s.label, size) for s in rows))) + 8
    gap, W, H = 34, NARROW, 16 + step * len(rows) + 3
    each = (W - first - gap - 26) / 2 if shares else W - first - 34
    second = first + each + gap
    top, bottom = max([s.dE for s in rows] + [1e-9]), 16 + step * len(rows) + 1
    out = [words(first, 8, '%s (%s)' % (SYMBOL[st.energy], st.unit), size, 'start')] + [words(second, 8, 'Population (%)', size, 'start')] * shares
    for k, s in enumerate(rows):
        y = 16 + step * (k + .5)
        a = first + each * max(0., s.dE) / top
        out += [words(first - 6, y + 2.6, wrap(s.label, size, 84)[0], size, 'end'),
                line(first, y, a, y, SOFT[0], 1.5), '<circle cx="%.1f" cy="%.1f" r="2.7" fill="%s"/>' % (a, y, SERIES[0]),
                words(a + 5, y + 2.6, marks.mark(s.dE, show(s.dE, 2 if top * EH_KCAL / UNITS[st.unit] < 10 or st.unit == 'eV' else 1)), size, 'start')]
        if shares:
            b = second + each * s.share / max(x.share for x in rows)
            out += ['<path d="M%.1f %.1fh%.2f%sv6%sh-%.2fz" fill="%s"/>' % (
                second, y - 4, max(0, b - second - 1), 'q1 0 1 1', 'q0 1 -1 1', max(0, b - second - 1), SERIES[0]),
                words(b + 4, y + 2.6, marks.mark(s.share, percent(s.share)), size, 'start')]
    out += [line(first, 14, first, bottom, HAIR)] + [line(second, 14, second, bottom, HAIR)] * shares
    return Figure('conformers', svg(W, H, out), False)


def percent(x):
    return '<0.1' if 0 < x < .0005 else show(100 * x)


def draw_spectrum(st, width=16.):
    """Infrared spectrum from the harmonic modes; for conformers the average over the populations."""
    got = [(s.core.freqs, s.core.ir, s.share if s.share is not None else 1.) for s in st.states if s.core and s.core.ir and any(s.core.ir)]
    if not got or sum(w for *_, w in got) < .99:
        return None
    lo, hi, W, H, left, right, top, base = 400, 4000, WIDE, 128, 36, WIDE - 8, 6, 104
    xs = [hi - (hi - lo) * k / 900 for k in range(901)]
    curve = [0.] * len(xs)
    for freqs, inten, w in got:
        for f, i in zip(freqs, inten):
            if f > 0 and i > 0:
                peak = w * 43.43 * i * 2 / (math.pi * width)                  # L/(mol cm) from km/mol, area kept
                for k, v in enumerate(xs):
                    curve[k] += peak / (1 + ((v - f) / (width / 2)) ** 2)
    if not max(curve):
        return None
    most = max(curve) * 1.18

    def x(v):
        return left + (hi - v) / (hi - lo) * (right - left)

    def y(v):
        return base - v / most * (base - top)

    out = y_axis(left, top, base, 0, most, 'ε (L mol⁻¹ cm⁻¹)', y) + [line(left, base, right, base, INK)]
    for v in range(4000, 399, -400):
        out += [line(x(v), base, x(v), base + 3, INK), words(x(v), base + 11, str(v))]
    out.append(words((left + W) / 2, H - 2, 'Wavenumber (cm⁻¹)', 8))
    out.append('<polyline points="%s" fill="none" stroke="%s" stroke-width="1.2" stroke-linejoin="round"/>' % (
        ' '.join('%.1f,%.1f' % (x(v), y(c)) for v, c in zip(xs, curve)), SERIES[0]))
    tops = sorted((k for k in range(1, 900) if curve[k - 1] < curve[k] >= curve[k + 1] and curve[k] > .06 * max(curve)), key=lambda k: -curve[k])
    named = []
    for k in tops:
        if all(abs(k - m) > 32 for m in named) and len(named) < 9:
            named.append(k)
            out.append(words(x(xs[k]), y(curve[k]) - 3, '%.0f' % xs[k], 7))
    return Figure('spectrum', svg(W, H, out), True)


RADII = dict(zip(ELEMENTS[1:97], [.31, .28, 1.28, .96, .84, .76, .71, .66, .57, .58, 1.66, 1.41, 1.21, 1.11, 1.07, 1.05, 1.02, 1.06, 2.03, 1.76, 1.7, 1.6,
             1.53, 1.39, 1.5, 1.42, 1.38, 1.24, 1.32, 1.22, 1.22, 1.2, 1.19, 1.2, 1.2, 1.16, 2.2, 1.95, 1.9, 1.75, 1.64, 1.54, 1.47, 1.46, 1.42, 1.39, 1.45,
             1.44, 1.42, 1.39, 1.39, 1.38, 1.39, 1.4, 2.44, 2.15, 2.07, 2.04, 2.03, 2.01, 1.99, 1.98, 1.98, 1.96, 1.94, 1.92, 1.92, 1.89, 1.9, 1.87, 1.87, 1.75,
             1.7, 1.62, 1.51, 1.44, 1.41, 1.36, 1.36, 1.32, 1.45, 1.46, 1.48, 1.4, 1.5, 1.5, 2.6, 2.21, 2.15, 2.06, 2., 1.96, 1.9, 1.87, 1.8, 1.69]))
COLOURS = {'H': '#ffffff', 'C': '#5a5a5a', 'N': '#3f6fd8', 'O': '#dd4540', 'F': '#58b368', 'Cl': '#3aa655', 'Br': '#a0522d', 'I': '#7b4fa8', 'S': '#e2b93b', 'P': '#e98a3a',
           'B': '#e6a79a', 'Si': '#c9a67c'}


def bonds(atoms, slack=1.25):
    """Pairs closer than the covalent radii allow for."""
    r = [RADII.get(a[0], 1.5) for a in atoms]
    out = set()
    for i, a in enumerate(atoms):
        for j in range(i):
            b = atoms[j]
            most = slack * (r[i] + r[j]) if (a[0], b[0]) != ('H', 'H') else .95
            if abs(a[1] - b[1]) < most and abs(a[2] - b[2]) < most and abs(a[3] - b[3]) < most and \
                    (a[1] - b[1]) ** 2 + (a[2] - b[2]) ** 2 + (a[3] - b[3]) ** 2 < most * most:
                out.add((j, i))
    return out


def alike(a, b):
    """Whether two structures number their atoms alike: they differ by a few bonds, and by no fewer if two atoms are exchanged."""
    if [x[0] for x in a] != [x[0] for x in b]:
        return False
    p, q = bonds(a), bonds(b)
    off = len(p ^ q)
    if off > min(8, 3 + len(a) / 3):
        return False
    for i, j in itertools.combinations(range(len(a)), 2) if off > 2 else ():
        if a[i][0] == a[j][0]:
            new = {i: j, j: i}
            if len(p ^ {tuple(sorted((new.get(m, m), new.get(n, n)))) for m, n in q}) < off:
                return False
    return True


NONMETALS = set('H He B C N O F Ne Si P S Cl Ar Ge As Se Br Kr Te I Xe'.split())


def reacting(st):
    """The bonds that each transition state makes or breaks: those that its neighbours on the path do not share."""
    out = {}
    for _, path in st.paths() if st.type == 'reaction' else ():
        for k, s in enumerate(path):
            if s.ts and s.atoms:
                near = [next((x.atoms for x in side if x.atoms and not x.ts and alike(s.atoms, x.atoms)), None) for side in (path[:k][::-1], path[k + 1:])]
                near = [bonds(a) for a in near if a]
                if near:
                    for i, j in near[0] ^ (near[1] if len(near) > 1 else bonds(s.atoms)):
                        (a, *p), (b, *q) = s.atoms[i], s.atoms[j]
                        d, r = math.dist(p, q), RADII.get(a, 1.5) + RADII.get(b, 1.5)
                        if d < (2. if 'H' in (a, b) else 3.2) and (d > 1.1 * r or not {a, b} <= NONMETALS):
                            out.setdefault(id(s), set()).add((i, j))
    return out


def tint(colour, part):
    """Mix with white, for atoms further away."""
    return '#' + ''.join('%02x' % round(int(colour[k:k + 2], 16) * (1 - part) + 255 * part) for k in (1, 3, 5))


def clear_of(a, b, w, balls, top, bottom):
    """The place for the middle of a text of width w next to the line from a to b, where it covers no atom."""
    dx, dy = b[0] - a[0], b[1] - a[1]
    length = math.hypot(dx, dy) + 1e-6
    nx, ny, best = -dy / length, dx / length, None
    for off, t, side in itertools.product((0, 3, 6, 10, 15), (.5, .35, .65), (1, -1)):
        gap = side * (off + 2 + w / 2 * abs(nx) + 2.4 * abs(ny))
        x, y = a[0] + t * dx + gap * nx, a[1] + t * dy + gap * ny
        bad = sum(max(0., r + .8 - math.hypot(max(abs(x - p) - w / 2, 0.), max(abs(y - q) - 2.4, 0.))) for p, q, r in balls)
        cost = 9 * (bad + max(0., top + 3 - y) + max(0., y - bottom + 3)) + off + (t != .5)
        if best is None or cost < best[0]:
            best = cost, x, y
    return best[1:]


DRAWN = 12                                                  # structures in one figure


def beside(views, shape, gap=1.8):
    """Put molecules in a row, or one below the other if that fits the shape (width over height) better."""
    best = None
    for k in (0, 1):
        at, out = 0., []
        for p in views:
            low, high = ([f(r[n] for r in p) for n in (0, 1)] for f in (min, max))
            move = [-(x + y) / 2 for x, y in zip(low, high)]
            move[k] = at - low[0] if k == 0 else -at - high[1]
            at += high[k] - low[k] + gap
            out += [(r[0] + move[0], r[1] + move[1], r[2]) for r in p]
        w, h = (max(r[n] for r in out) - min(r[n] for r in out) + 1. for n in (0, 1))
        if best is None or max(w / shape, h) < best[0]:
            best = max(w / shape, h), out
    return best[1]


def drawn(st):
    """States with coordinates, and the molecules of each: several for a sum."""
    out = [(s, [x.atoms for x in s.parts or [s]]) for s in st.states]
    return [(s, m) for s, m in out if all(m)]


def draw_structures(st, marks, most=80):
    """Ball-and-stick drawings on one scale, all seen from the same side."""
    states = drawn(st)[:DRAWN]
    sizes = [sum(map(len, m)) for _, m in states]
    if not states or max(sizes) > most or min(sizes) < 2:
        return None
    across = min(len(states), 4 if len(states) != 5 else 5)
    W = NARROW if len(states) <= 2 else WIDE
    cell, c, d = W / across, math.cos(.21), math.sin(.21)
    before, views, making = [], [], reacting(st)

    def seen(atoms):
        """Coordinates on the page: turned like an earlier structure with the same numbering, otherwise along the principal axes."""
        like = next((x for x in before[::-1] if alike(x, atoms)), None)
        turn = fit(like, atoms)[1] if like else frame(atoms, True)[1]
        p = [tuple(sum(e[k] * r[k] for k in range(3)) for e in turn) for r in centred(atoms)]
        if not like:
            p = [(x, y * c - z * d, y * d + z * c) for x, y, z in p]
            p = [(x * c + z * d, y, z * c - x * d) for x, y, z in p]
        before.append([(a[0],) + r for a, r in zip(atoms, p)])
        return p

    for s, molecules in states:
        atoms, bond = [], set()
        for m in molecules:
            bond |= {(i + len(atoms), j + len(atoms)) for i, j in bonds(m)}
            atoms += m
        looks = [seen(m) for m in molecules]
        views.append((s, atoms, looks[0] if len(looks) == 1 else beside(looks, (cell - 10) / 104), bond))
    wide = max(max(r[0] for r in p) - min(r[0] for r in p) for _, _, p, _ in views) + 1.
    high = max(max(r[1] for r in p) - min(r[1] for r in p) for _, _, p, _ in views) + 1.
    scale = min((cell - 10) / wide, 104 / high, 24)
    tall, out = high * scale + 26, []
    for n, (s, atoms, p, bond) in enumerate(views):
        x0 = cell * (n % across + .5) - scale * (max(r[0] for r in p) + min(r[0] for r in p)) / 2
        y0 = tall * (n // across) + high * scale / 2 + 2 + scale * (max(r[1] for r in p) + min(r[1] for r in p)) / 2
        near, far = max(r[2] for r in p), min(r[2] for r in p)
        q = [(x0 + scale * r[0], y0 - scale * r[1], r[2], .45 * (near - r[2]) / (near - far + 1e-6)) for r in p]
        items, el = [], [a[0] for a in atoms]
        dashed = making.get(id(s), set())
        size = [scale * (.21 if e == 'H' else .33 if e in COLOURS else .45) for e in el]
        for i, j in bond - dashed:
            a, b = q[i], q[j]
            mx, my, far_ = (a[0] + b[0]) / 2, (a[1] + b[1]) / 2, scale * max(math.dist(p[i], p[j]), 1e-3)

            def between(u, v):                                          # from the surface of one atom to that of the other
                u, v = u * size[i] / far_, v * size[j] / far_
                return [x + (y - x) * u if k < 3 else x for k, (x, y) in enumerate(zip(a, b))], [y + (x - y) * v if k < 3 else y for k, (x, y) in enumerate(zip(a, b))]

            flat = math.hypot(b[0] - a[0], b[1] - a[1]) + 1e-6             # the rim starts outside both atoms as they are seen
            u, v = 1.1 * size[i] / flat, 1.1 * size[j] / flat
            rim = [a[0] + (b[0] - a[0]) * u, a[1] + (b[1] - a[1]) * u, b[0] + (a[0] - b[0]) * v, b[1] + (a[1] - b[1]) * v] if u + v < 1 else ()
            a, b = between(.9, .9)
            w = scale * (.17 if 'H' in (el[i], el[j]) else .2)
            halves = ''.join(line(v[0], v[1], mx, my, tint(COLOURS.get(el[k], '#9a86b8') if el[k] != 'H' else '#a8a8a8', v[3]), round(w, 2)) for k, v in ((i, a), (j, b)))
            items.append(((a[2] + b[2]) / 2, (line(*rim, '#ffffff', round(w + 1.6, 2)) if rim else '') + halves))
        balls = [(v[0], v[1], r) for v, r in zip(q, size)]
        for i, j in sorted(dashed):
            a, b = q[i], q[j]
            items.append(((a[2] + b[2]) / 2, line(a[0], a[1], b[0], b[1], GREY, 1, 'stroke-dasharray="2.4 1.8"')))
            text = '%.2f' % math.dist(p[i], p[j])
            x, y = clear_of(a, b, text_width(text, 6.5), balls, tall * (n // across), tall * (n // across) + high * scale)
            balls += [(x + k, y, 3) for k in (-4, 0, 4)]
            at = x, y + 2.3, text, 6.5
            items.append((1e3, words(*at, extra='stroke="#ffffff" stroke-width="2" stroke-linejoin="round"') + words(*at)))      # a white rim, then the text
        for i, v in enumerate(q):
            items.append((v[2], '<circle cx="%.1f" cy="%.1f" r="%.2f" fill="%s" stroke="%s" stroke-width=".6"/>' % (
                v[0], v[1], size[i], tint(COLOURS.get(el[i], '#9a86b8'), v[3]), tint('#4a4a4a', v[3]))))
        out += [x for _, x in sorted(items, key=lambda x: x[0])]
        y = tall * (n // across) + high * scale + 13
        x = cell * (n % across + .5)
        out.append(words(x, y, wrap(s.label, 7.5, cell - 6)[0], 7.5, extra='font-weight="bold"'))
        if s.dE is not None:
            out.append(words(x, y + 9, marks.mark(s.dE, show(s.dE, decimals(st))), 7.5))
    return Figure('structures', svg(W, tall * math.ceil(len(views) / across), out), W == WIDE)


DASHES = ('', 'stroke-dasharray="5 2.5"', 'stroke-dasharray="1.6 2"')
FEW, LEGEND = 30, 9                                             # points that are shown as such, and curves that can be told apart


def extent(values, room=.06, zero=True):
    """The range of an axis. It begins at zero if the values come close to it."""
    lo, hi = min(values), max(values)
    if hi - lo <= 1e-9 * max(abs(lo), abs(hi)):
        half = abs(lo) / 10 or 1.
        return lo - half, hi + half
    a = 0. if zero and 0 <= lo < .35 * hi else lo - room * (hi - lo)
    return a, 0. if zero and 0 >= hi > .35 * lo else hi + room * (hi - lo)


def scaled(lo, hi, name, unit):
    """(factor, title) for an axis: 120000 and 0.00003 leave their power of ten to the title."""
    most = max(abs(lo), abs(hi))
    e = 3 * math.floor(math.log10(most) / 3 + 1e-9) if most and not .01 <= most < 1e5 else 0
    unit = ' '.join(x for x in ('10' + small('^{%s}' % show(e, 0)) if e else '', unit) if x)
    return 10. ** -e, '%s (%s)' % (name, unit) if unit and name else name or unit


ITEM = re.compile(r'(?i)(window|run|replica|rep|chain|trial|set|sample|model|state|system|traj(ectory)?|md|sim(ulation)?|copy|residue|res|mol(ecule)?|protein|(mono|proto|di)mer|subunit|seed|series|'
                  r'path(way)?|variant|mutant|compound|ligand|site|step|column|exp|file|level|k|t)s?')        # such names count the curves, they do not say what is drawn


def shared_words(ys):
    """What curves with one axis have in common: 'PMF' for 'PMF WT' and 'PMF K45A'."""
    split_ = [y.name.split() for y in ys]
    front = [w[0] for w in itertools.takewhile(lambda w: len(set(w)) == 1, zip(*split_))]
    back = [w[0] for w in itertools.takewhile(lambda w: len(set(w)) == 1, zip(*[x[::-1] for x in split_]))][::-1]
    both = ' '.join(front or back)
    return both if both and not ITEM.fullmatch(both) else 'Energy' if ys[0].unit in UNITS else ''


def numbered(ys):
    """Whether the names of columns differ in a number only: 'window 1' and 'window 2' are the same quantity."""
    return len({re.sub(r'\d+', '', y.name) for y in ys}) == 1


def panels_of(ys):
    """Columns that can share an axis: they have the same unit, and none of them is flat next to another."""
    out = []
    for y in ys:
        v = [y.values[k] for k in y.rows]
        lo, hi = min(v), max(v)
        for g in out:
            a, b = min(lo, g[1]), max(hi, g[2])
            alike_ = b - a <= 6 * max(hi - lo, g[2] - g[1]) if y.unit or numbered([y, g[0][0]]) else max(abs(a), abs(b)) <= 5 * max(abs(x) for x in (lo, hi)) and max(abs(a), abs(b)) <= 5 * max(abs(g[1]), abs(g[2]))
            if g[0][0].unit == y.unit and alike_:
                g[0].append(y)
                g[1:] = a, b
                break
        else:
            out.append([[y], lo, hi])
    return [g[0] for g in out]


def thin(points, slices):
    """The lowest and the highest of the points in each of so many slices: more cannot be seen in print."""
    if len(points) <= 2 * slices:
        return points
    out, each = [], len(points) / slices
    for k in range(slices):
        part = points[int(k * each):int((k + 1) * each)]
        out += sorted({min(part, key=lambda p: p[1]), max(part, key=lambda p: p[1])})
    return out


def marker(n, x, y, r):
    """The sign of the nth series: a circle, a square or a triangle."""
    c = 'fill="%s" stroke="#fff" stroke-width=".5"' % SERIES[n % 3]
    if n < 3:
        return '<circle cx="%.1f" cy="%.1f" r="%g" %s/>' % (x, y, r, c)
    return '<polygon points="%s" %s/>' % (' '.join('%.1f,%.1f' % (x + a * r, y + b * r) for a, b in (((-.9, -.9), (.9, -.9), (.9, .9), (-.9, .9)) if n < 6 else ((0, -1.2), (1.1, .8), (-1.1, .8)))), c)


def legend(ys, left, right, sign):
    """(lines of [(x, name, sign)]) above a panel."""
    rows, x = [[]], left
    for n, y in enumerate(ys):
        name = cut_text(y.name, 7.5, right - left - 20)
        wide = 18 + text_width(name, 7.5) + 10
        if rows[-1] and x + wide - 10 > right:
            rows.append([])
            x = left
        rows[-1].append((x, name, n))
        x += wide
    return rows


def curves_in(ys, marks, turns, x, y, points):
    """What stands in one panel: bands or bars of errors, curves or points, and the numbers at maxima and minima."""
    under, out, names, boxes = [], [], [], []
    few, plain_ = max(len(c.rows) for c in ys) <= FEW, len(ys) > LEGEND
    for n, c in enumerate(ys):
        rows = c.rows if points else sorted(c.rows, key=lambda k: c.x.values[k])
        at = [(x(c.x.values[k]), y(c.values[k])) for k in rows]
        whole = [(x(c.x.values[k]), y(c.values[k] - c.errors[k]), y(c.values[k] + c.errors[k])) for k in rows if c.errors and c.errors[k] is not None]
        if points:
            if len(at) > 2000:
                seen = {(round(a), round(b)): 'M%.1f %.1fh0' % (a, b) for a, b in at}
                out.append('<path d="%s" fill="none" stroke="%s" stroke-width="1.4" stroke-linecap="round"/>' % (''.join(seen.values()), SERIES[0 if plain_ else n % 3]))
                continue
            under += [line(a, b, a, c_, SOFT[0 if plain_ else n % 3], .9) for a, b, c_ in whole]
            out += [marker(0 if plain_ else n, a, b, 2.7 if len(at) <= 200 else 1.6) for a, b in at]
            continue
        if len(whole) > 1 and not plain_:
            whole = whole[::max(1, len(whole) // 300)]
            under.append('<polygon points="%s" fill="%s" fill-opacity=".45"/>' % (' '.join('%.1f,%.1f' % p for p in [(a, b) for a, b, _ in whole] + [(a, b) for a, _, b in whole[::-1]]), SOFT[n % 3]))
        rough = len(at) > 100 and sum((a[1] - b[1]) * (b[1] - d[1]) < 0 for a, b, d in zip(at, at[1:], at[2:])) > len(at) / 4
        look = 'fill="none" stroke="%s" stroke-width="%s" stroke-linejoin="round"%s' % (
            SERIES[0 if plain_ else n % 3], '.6' if plain_ else '.8' if rough else '1.4', ' ' + DASHES[n // 3] if not plain_ and n > 2 else '')
        out.append('<polyline points="%s" %s/>' % (' '.join('%.1f,%.1f' % p for p in thin(at, 700)), look))
        if few and not plain_:
            out += [marker(n, a, b, 2) for a, b in at]
        for t in turns if len(turns) < 8 else ():
            a, b, text = x(c.x.values[t.row]), y(c.values[t.row]), c.text(t.row)
            half = text_width(text, 7.5) / 2
            a = min(max(a, x.left + half + 2), x.right - half)
            box = a - half, b - (12 if t.sign > 0 else -4), a + half, b - (4 if t.sign > 0 else -12)
            if not any(box[0] < q[2] + 2 and q[0] < box[2] + 2 and box[1] < q[3] and q[1] < box[3] for q in boxes):
                boxes.append(box)
                names.append(words(a, b + (-5 if t.sign > 0 else 10.5), marks.mark(c.num(t.row), text), 7.5))
    return under + out + names


class Scale:
    """From numbers to places on the page."""

    def __init__(self, lo, hi, a, b):
        self.lo, self.hi, self.a, self.b, self.left, self.right = lo, hi, a, b, min(a, b), max(a, b)

    def __call__(self, v):
        return self.a + (v - self.lo) / (self.hi - self.lo) * (self.b - self.a)


def shade(part):
    """From a light to a very dark blue."""
    stops = (226, 237, 251), (150, 196, 246), (37, 125, 224), (16, 58, 120)
    n = min(int(3 * part), 2)
    return '#%02x%02x%02x' % tuple(round(a + (b - a) * (3 * part - n)) for a, b in zip(stops[n], stops[n + 1]))


def contours(z, us, vs, bounds):
    """The outlines of what lies above every bound, as closed lines that are straight between the values of neighbours. z: {(number in us, number in vs): value}"""
    cells = {(i, j) for i, j in z if (i + 1, j) in z and (i, j + 1) in z and (i + 1, j + 1) in z}
    ways, between, out = [{} for _ in bounds], lambda a, b: (a, b) if a < b else (b, a), []          # ways: from every point to the next one
    for i, j in cells:
        ring = (i, j), (i + 1, j), (i + 1, j + 1), (i, j + 1), (i, j)
        v = [z[c] for c in ring[:4]]
        for n in range(bisect_right(bounds, min(v)), bisect_right(bounds, max(v))):
            up = [x >= bounds[n] for x in v * 2]
            turn = (1, 2, 3) if sum(v) / 4 >= bounds[n] else (3, 2, 1)          # two high corners across: joined if the middle is high
            for k in range(4):
                if up[k] and not up[k + 1]:                     # the line leaves the cell here, and comes in where it rises again
                    m = next((k + t) % 4 for t in turn if not up[(k + t) % 4] and up[(k + t) % 4 + 1])
                    ways[n].setdefault(between(*ring[k:k + 2]), []).append(between(*ring[m:m + 2]))
        for a, b, beyond in zip(ring, ring[1:], ((i, j - 1), (i + 1, j), (i, j + 1), (i - 1, j))):
            if beyond not in cells:                             # the edge of the map
                for n, level in enumerate(bounds):
                    if max(z[a], z[b]) >= level:
                        ways[n].setdefault(a if z[a] >= level else between(a, b), []).append(b if z[b] >= level else between(a, b))

    def spot(p, level):
        if isinstance(p[0], int):
            return us[p[0]], vs[p[1]]
        (a, b), (c, d) = p
        part = (level - z[a, b]) / (z[c, d] - z[a, b])
        return us[a] + part * (us[c] - us[a]), vs[b] + part * (vs[d] - vs[b])

    for level, way in zip(bounds, ways):
        out.append([])
        while way:
            start = at = next(iter(way))
            line_ = []
            while not line_ or at != start:
                line_.append(spot(at, level))
                following = way[at]
                new = following.pop()
                if not following:
                    del way[at]
                at = new
            line_ = [p for p, q in zip(line_, line_[-1:] + line_) if p != q]
            bends = [q for p, q, r in zip(line_[-1:] + line_, line_, line_[1:] + line_[:1]) if abs((q[0] - p[0]) * (r[1] - q[1]) - (q[1] - p[1]) * (r[0] - q[0])) > 1e-9]
            if bends:
                out[-1].append(bends)
    return out


class Side:
    """An axis of a map with its places. Few of them are squares of one size, each with its number."""

    def __init__(self, c, rows, smooth):
        v = sorted({c.values[k] for k in rows})
        self.v = v = v[::math.ceil(len(v) / 200)]
        self.names, self.unit, self.number = [], c.unit, {x: n for n, x in enumerate(v)}
        self.f, self.title = scaled(v[0], v[-1], c.name, c.unit)
        if smooth:
            self.edges = v
        elif len(v) <= 12:
            self.names, self.edges = ['%.6g' % (x * self.f) for x in v], [k - .5 for k in range(len(v) + 1)]
            if any('e' in x for x in self.names):               # from 1e-9 to 1e-3
                self.names, self.title = [c.show(x) for x in v], c.title
            self.names, self.f = [x.replace('-', '−') for x in self.names], 1.
        else:
            self.edges = [v[0] - (v[1] - v[0]) / 2] + [(a + b) / 2 for a, b in zip(v, v[1:])] + [v[-1] + (v[-1] - v[-2]) / 2]
        self.lo, self.hi = self.edges[0] * self.f, self.edges[-1] * self.f

    def place(self, value):
        return self.number[value] if self.names else value

    def widest(self):
        at, digits = ticks(self.lo, self.hi, unit=self.unit)
        return max(text_width(x, 7.5) for x in self.names or [show(v, digits) for v in at])


def draw_map(t, marks):
    """A colour for every place on two axes. Energies are dark where they are low, other quantities where they are high."""
    ys, out, top = in_figure(t), [], 17
    W, each = (NARROW, NARROW) if len(ys) == 1 else (WIDE, (WIDE - 14) / 2)
    for n, y in enumerate(ys):
        low, high, _ = heights(y, ys)
        high = high if high > low else low + (abs(low) or 1)
        f, title = scaled(low, high, t.axis or y.name, y.unit)
        at, digits = ticks(low * f, high * f, 10, y.unit)
        bounds = [low] + [v / f for v in at if low + 1e-6 * (high - low) < v / f < high - 1e-6 * (high - low)] + [high]
        colours = [shade(k / max(1, len(bounds) - 2)) for k in range(len(bounds) - 1)][::-1 if y.basins else 1]
        for smooth in (True, False):                            # few places are squares, and so are places without neighbours
            a, b = (Side(c, y.rows, smooth) for c in (y.x, y.over))
            z = {(a.number[y.x.values[k]], b.number[y.over.values[k]]): k for k in y.rows if y.x.values[k] in a.number and y.over.values[k] in b.number}
            if min(len(a.v), len(b.v)) > 12 and sum((i + 1, j) in z and (i, j + 1) in z and (i + 1, j + 1) in z for i, j in z) > .8 * len(z):
                break
        start, bottom = n % 2 * (each + 14), top + 140
        left, right = start + b.widest() + 22, start + each - 22 - max(text_width(show(v, digits), 7.5) for v in at)
        px, py, bar = Scale(a.edges[0], a.edges[-1], left, right), Scale(b.edges[0], b.edges[-1], bottom, top), Scale(low, high, bottom, top)
        if smooth:
            shapes = [['M%sZ' % 'L'.join('%.1f %.1f' % p for p in x) for x in lines] for lines in contours(
                {c: y.values[k] for c, k in z.items()}, [px(v) for v in a.v], [py(v) for v in b.v], bounds[:-1])]
        else:
            shapes = [[] for _ in colours]
            level = {c: min(max(bisect_right(bounds, y.values[k]) - 1, 0), len(colours) - 1) for c, k in z.items()}
            for j in range(len(b.v)):                           # neighbours of one colour are one shape
                for colour, run in itertools.groupby(range(len(a.v)), lambda i: level.get((i, j))):
                    run = list(run)
                    if colour is not None:
                        shapes[colour].append('M%.1f %.1fH%.1fV%.1fH%.1fZ' % (px(a.edges[run[0]]), py(b.edges[j]), px(a.edges[run[-1] + 1]), py(b.edges[j + 1]), px(a.edges[run[0]])))
        out += ['<path fill="%s"%s d="%s"/>' % (c, '' if smooth else ' stroke="%s" stroke-width=".4"' % c, ''.join(x)) for c, x in zip(colours, shapes) if x]
        out += ['<path fill="none" stroke="#fff" stroke-width=".7" d="%s"/>' % ''.join(shapes[0])] * smooth          # the colours lie on each other, which shows at their common rim
        if not smooth and not y.basins and (bottom - top) / len(b.v) > 9 and (right - left) / len(a.v) > 3 + max(text_width(y.text(k), 7) for k in z.values()):
            out += [words(px(i), py(j) + 2.5, marks.mark(y.num(k), y.text(k)), 7, extra='fill="#fff"' if level[i, j] > .45 * len(colours) else '') for (i, j), k in z.items()] if a.names and b.names else []
        out += ['<rect x="%.1f" y="%.1f" width="8" height="%.1f" fill="%s" stroke="%s" stroke-width=".3"/>' % (right + 8, bar(q), bar(p) - bar(q), c, c) for c, p, q in zip(colours, bounds, bounds[1:])]
        out += [words(right + 20, bar(v / f) + 2.6, show(v, digits), 7.5, 'start') for v in at] + [words(start + each - 2, top - 9, cut_text(title, 8, each - 30), 8, 'end')]
        if len(t.parts) > 1:
            out.append(words(left, top - 9, cut_text(y.name, 8, right - left - text_width(title, 8)), 8, 'start'))
        out += y_axis(left, top, bottom, b.lo, b.hi, cut_text(b.title, 8, bottom - top), lambda v: py(v / b.f), start + 8, b.unit, b.names)
        out += x_axis(bottom, left, right, a.lo, a.hi, cut_text(a.title, 8, right - left), lambda v: px(v / a.f), a.unit, a.names)
        spot = lambda k: (px(a.place(y.x.values[k])), py(b.place(y.over.values[k])))
        out += ['<path fill="#fff" stroke="%s" stroke-width=".6" d="M%.1f %.1fl3 3l3 -3l-3 -3z"/>' % (INK, spot(way)[0] - 3, spot(way)[1]) for _, way, _ in y.basins if way is not None]
        for (k, *_), letter in zip(y.basins, 'ABCDE'):
            out += ['<circle cx="%.1f" cy="%.1f" r="4.6" fill="#fff" stroke="%s" stroke-width=".6"/>' % (spot(k) + (INK,)), words(spot(k)[0], spot(k)[1] + 2.5, letter, 7)]
        top = bottom + 45 if n % 2 else top
    return Figure('map', svg(W, bottom + 26, out), W == WIDE)


def in_figure(t):
    """The columns that a figure has room for."""
    if t.over:
        return t.ys[:4]
    if t.kind in ('line', 'points'):
        return [y for g in panels_of(t.ys)[:8] for y in g]
    return t.ys[:5 if max(len(y.rows) for y in t.ys) <= 25 else 4]


def draw_curves(t, marks):
    """Curves or points against numbers. A column of another unit or size gets a panel of its own."""
    ys, points = in_figure(t), t.kind == 'points'
    groups = panels_of(ys)
    one, equal = len(groups) == 1, points and all(comparable(y.x, y) for y in ys)
    W, across, xs = NARROW if one else WIDE, 1 if one else 2, [y.x.values[k] for y in ys for k in y.rows]
    x_range, high, out, top = extent(xs, .06 if points else 0., False), 128 if one else 96, [], 4
    if equal:
        both = extent(xs + [y.values[k] + s * (y.errors[k] or 0 if y.errors else 0) for y in ys for k in y.rows for s in (-1, 1)], .06, False)
        x_range, high = both, 0
    fx, x_title = scaled(*x_range, t.x.name, t.x.unit)
    parts = []
    for g in groups:
        turns = t.turns[t.ys.index(g[0])] if t.turns and len(g) == 1 else []
        v = [y.values[k] + s * (y.errors[k] or 0 if y.errors else 0) for y in g for k in y.rows for s in (-1, 1)]
        lo, hi = both if equal else extent(v, .13 if turns else .06, not turns)
        fy, title = scaled(lo, hi, t.axis or (g[0].name if len(g) == 1 else shared_words(g)), g[0].unit)
        at, digits = ticks(lo * fy, hi * fy, unit=g[0].unit)
        parts.append((g, turns, lo, hi, fy, title, max([text_width(show(a, digits), 7.5) for a in at] or [0]) + (22 if title else 9)))
    margins = [max(p[-1] for p in parts[c::across]) for c in range(min(across, len(parts)))]
    each = W / across
    for r in range(0, len(parts), across):
        row = parts[r:r + across]
        keys = [legend(g, c * each + margins[c], (c + 1) * each - 4, points) if 1 < len(g) <= LEGEND else [] for c, (g, *_) in enumerate(row)]
        base = top + 11 * max(map(len, keys)) + 3
        for c, (g, turns, lo, hi, fy, title, _) in enumerate(row):
            left, right = c * each + margins[c], (c + 1) * each - 8
            bottom = base + (high or right - left)
            x, y = Scale(*x_range, left, right), Scale(lo, hi, bottom, base)
            for n, names in enumerate(keys[c]):
                for a, name, k in names:
                    h = top + 11 * n + 4
                    out += [marker(k, a + 7, h, 2.7) if points else line(a, h, a + 14, h, SERIES[k % 3], 1.6, DASHES[k // 3]), words(a + 18, h + 2.6, name, 7.5, 'start')]
            if equal:
                out.append(line(left, bottom, right, base, HAIR))
            elif lo < 0 < hi:
                out.append(line(left, y(0), right, y(0), HAIR, .6))
            last = r + c + across >= len(parts)                 # the lowest panel of its column
            out += y_axis(left, base, bottom, lo * fy, hi * fy, cut_text(title, 8, bottom - base + 8), lambda v: y(v / fy), c * each + 8, g[0].unit)
            out += x_axis(bottom, left, right, x_range[0] * fx, x_range[1] * fx, cut_text(x_title, 8, right - left) if last else '', lambda v: x(v / fx), t.x.unit)
            out += curves_in(g, marks, turns, x, y, points)
        top = bottom + 28
    return Figure('curves', svg(W, top - 2, out), W == WIDE)


def filled(ys):
    """The rows in which one of the columns holds a number."""
    return sorted(set().union(*(y.rows for y in ys)))


def draw_values(t, marks):
    """A dot for every name, and a panel for every column."""
    ys = in_figure(t)
    rows, size = filled(ys), 7.5
    first = max(12, min(130, max(text_width(t.x.cells[k], size) for k in rows))) + 8
    W = NARROW if NARROW - first >= 88 * len(ys) else WIDE
    step, each = 13 if len(rows) <= 12 else 11, (W - first - 16 * (len(ys) - 1)) / len(ys)
    ranges, titles = [], []
    for y in ys:
        off = {k: y.errors[k] or 0 if y.errors else 0 for k in y.rows}
        low, high = min(y.values[k] - off[k] for k in y.rows), max(y.values[k] + off[k] for k in y.rows)
        v = [y.values[k] for k in y.rows]
        log = min(v) > 0 and max(v) > 300 * min(v)
        f, title = (1., y.title) if log else scaled(low, high, y.name, y.unit)
        ranges.append((off, low, high, f, log))
        titles.append([cut_text(x, size, each) for x in wrap(title, size, each)])
    top = 5 + 9.5 * max(map(len, titles))
    bottom = top + step * len(rows) + 1
    out = [words(first - 6, top + step * (n + .5) + 2.6, cut_text(t.x.cells[k], size, first - 8), size, 'end') for n, k in enumerate(rows)]
    for c, y in enumerate(ys):
        a, v, (off, low, high, f, log) = first + c * (each + 16), [y.values[k] for k in y.rows], ranges[c]
        texts = {k: y.text(k) if f == 1 else show(y.values[k] * f, min(2, max(0, y.decimals - round(math.log10(f))))) for k in y.rows}
        zero = not log and (low <= 0 <= high or 0 < low < .5 * high or 0 > high > .5 * low)
        lo, hi = (min(low, 0), max(high, 0)) if zero else extent([low, high], .08, False) if not log else (
            10. ** math.floor(math.log10(min(v)) + 1e-9), 10. ** math.ceil(math.log10(max(v + [high])) - 1e-9))
        if hi <= lo:
            lo, hi = lo - 1, hi + 1
        place = (lambda v: math.log10(v)) if log else (lambda v: v)
        wide = max(text_width(x, size) for x in texts.values()) + 6
        px = Scale(place(lo), place(hi), a + (wide if zero and low < 0 else 3), a + each - (wide if high > 0 or not zero else 3))
        out += [words(a, 8 + 9.5 * n, w, size, 'start') for n, w in enumerate(titles[c])]
        for n, k in enumerate(rows):
            if k not in y.rows:
                continue
            h, v, e = top + step * (n + .5), y.values[k], off[k]
            out.append(line(px(0), h, px(v), h, SOFT[0], 1.5) if zero else line(px.left, h, px(place(v)), h, HAIR, .5))
            ends = [px(place(max(v - e, lo))), px(place(v + e))]
            if e:
                out += [line(ends[0], h, ends[1], h, INK, .8)] + [line(q, h - 2, q, h + 2, INK, .8) for q in ends]
            side = -1 if zero and (v < 0 or high <= 0) else 1
            out += ['<circle cx="%.1f" cy="%.1f" r="2.7" fill="%s"/>' % (px(place(v)), h, SERIES[0]),
                    words(ends[side > 0] + 5 * side, h + 2.6, marks.mark(y.num(k), texts[k]), size, 'start' if side > 0 else 'end')]
        if zero:
            out.append(line(px(0), top - 2, px(0), bottom, HAIR))
        out.append(line(px.left, bottom, px.right, bottom, INK))
        at, digits = ([10. ** e for e in range(round(math.log10(lo)), round(math.log10(hi)) + 1)], 0) if log else ticks(lo * f, hi * f, 4, y.unit)
        at = [(px(place(v if log else v / f)), '10' + small('^{%s}' % show(math.log10(v), 0)) if log else show(v, digits)) for v in at]
        room = max(text_width(x, 7) for _, x in at) + 3 if at else 0
        skip = next((n for n in range(1, len(at)) if n * abs(at[1][0] - at[0][0]) > room), max(1, len(at)))
        for n, (b, text) in enumerate(at):
            half = text_width(text, 7) / 2
            out.append(line(b, bottom, b, bottom + 3, INK))
            if not n % skip and a - 8 <= b - half and b + half <= min(a + each + 8, W):
                out.append(words(b, bottom + 10.5, text, 7))
    return Figure('values', svg(W, bottom + 13, out), W == WIDE)


def draw_sticks(t, marks):
    """A stick for every name in the order of the table, with the names of the five largest."""
    ys = in_figure(t)
    rows = filled(ys)
    inside = [re.findall(r'\d+', t.x.cells[k]) for k in rows]
    counted = [int(x[0]) for x in inside if len(x) == 1 and len(x[0]) < 7]
    numbered = len(counted) == len(rows) and all(a < b for a, b in zip(counted, counted[1:]))          # residues have numbers of their own
    at = dict(zip(rows, counted if numbered else range(1, len(rows) + 1)))
    out, top, high, frames = [], 6, 100 if len(ys) > 1 else 120, []
    for y in ys:
        v = [y.values[k] for k in y.rows]
        lo, hi = min(v + [0.]), max(v + [0.])
        lo, hi = lo - .12 * (hi - lo) * (lo < 0), hi + .12 * (hi - lo) * (hi > 0)
        lo, hi = (lo, hi) if hi > lo else (-1., 1.)
        f, title = scaled(lo, hi, y.name, y.unit)
        values, digits = ticks(lo * f, hi * f, unit=y.unit)
        frames.append((y, lo, hi, f, title, 22 + max(text_width(show(a, digits), 7.5) for a in values)))
    left, right = max(x[-1] for x in frames), WIDE - 8
    px = Scale(min(at.values()) - 1, max(at.values()) + 1, left, right)
    for n, (y, lo, hi, f, title, _) in enumerate(frames):
        bottom = top + high
        py, wide = Scale(lo, hi, bottom, top), min(4., max(.5, .62 * (right - left) / (px.hi - px.lo)))
        sticks = {}                                             # those that fall on each other are one
        for k in sorted(y.rows, key=lambda k: abs(y.values[k])):
            sticks[round(4 * px(at[k])), y.values[k] < 0] = k
        out += [line(px(at[k]), py(0), px(at[k]), py(y.values[k]), SERIES[0], round(wide, 2)) for k in sorted(sticks.values())]
        out += [line(left, py(0), right, py(0), INK, .5)] * (lo < 0)
        boxes = []
        for k in sorted(y.rows, key=lambda k: -abs(y.values[k]))[:5]:
            name = cut_text(t.x.cells[k], 7.5, 90)
            half, up = text_width(name, 7.5) / 2, y.values[k] >= 0
            a, b = min(max(px(at[k]), left + half + 2), right - half), py(y.values[k]) + (-3 if up else 8.5)
            box = a - half - 2, b - 7, a + half + 2, b + 2
            if not any(box[0] < q[2] and q[0] < box[2] and box[1] < q[3] and q[1] < box[3] for q in boxes):
                boxes.append(box)
                out.append(words(a, b, name, 7.5))
        out += y_axis(left, top, bottom, lo * f, hi * f, cut_text(title, 8, high + 6), lambda v: py(v / f), unit=y.unit)
        if n == len(frames) - 1:
            out += x_axis(bottom, left, right, px.lo, px.hi, cut_text(t.x.name + ('' if numbered else ' (in the order of the table)'), 8, right - left), px)
        top = bottom + 10
    return Figure('sticks', svg(WIDE, top + 15, out), True)


def caption_of(t):
    """What a figure from a table shows, and what the reader cannot know."""
    out, errors = [t.name + '.'], any(y.errors for y in t.ys)
    if t.kind == 'points' and all(comparable(y.x, y) for y in t.ys):
        out.append('The line marks equal values.')
    if t.over:
        tops = [with_unit(y, top) + ' have the %s colour.' % ('lightest' if y.basins else 'darkest') if top else '' for y, top in ((y, heights(y, in_figure(t))[2]) for y in in_figure(t))]
        out += ['Values above ' + tops[0]] * bool(tops[0]) if len(set(tops)) == 1 else ['Values of %s above %s' % (y.word, x) for y, x in zip(t.ys, tops) if x]
        if any(len({y.x.values[k] for k in y.rows}) * len({y.over.values[k] for k in y.rows}) > len(y.rows) for y in in_figure(t)):
            out.append('White places have no value.')
        most = max(len(y.basins) for y in in_figure(t))
        out += ['Circles mark the minima, and diamonds the lowest passes.' if most > 1 else 'The circle marks the minimum.'] * (most > 0)
    elif errors and len(t.ys) <= LEGEND:
        out.append('The band shows the error.' if t.kind == 'line' else 'Bars show the error.')
    some = len(in_figure(t))
    if some < len(t.ys):
        out.append('The figure shows %s%s of %s columns.' % ('' if t.kind in ('line', 'points') else 'the first ', number(some), number(len(t.ys))))
    elif t.kind in ('line', 'points') and any(len(g) > LEGEND for g in panels_of(t.ys)):
        out.append('All %d columns are drawn alike.' % len(t.ys))
    return ' '.join(out)


def draw_table(t, marks):
    if t.kind == 'none':
        return None
    return (draw_map if t.over else draw_curves if t.kind != 'bars' else draw_values if max(len(y.rows) for y in t.ys) <= 25 else draw_sticks)(t, marks)


def figures(st, marks=None):
    marks = Marks() if marks is None else marks
    out = []
    if st.type == 'reaction' and len(st.states) > 1:
        out.append(draw_profile(st, marks))
    if st.type in ALIKE and len(st.states) > 1:
        out.append(draw_conformers(st, marks))
    out.append(draw_structures(st, marks))
    if st.type in ('conformers', 'single'):
        out.append(draw_spectrum(st))
    return [f for f in out if f]

# ---------------------------------------------------------------- the paper as a list of blocks

# Inline marks: *italic*  **bold**  _{sub}  ^{super}  ~{small, on a line of its own}. Numbers carry a tag that leads to their source.

def basis_refs(name, elements):
    k, out = name.lower(), []
    rows = {ELEMENTS.index(e) for e in elements if e in ELEMENTS}
    if k.startswith('sto-3g'):
        out = ['sto3g']
    elif k.startswith('3-21'):
        out = ['321g']
    elif k.startswith('6-31'):
        out = ['pople311'] + ['mclean'] * any(11 <= z <= 18 for z in rows) if k.startswith('6-311') else ['pople'] + ['polar'] * ('(' in k)
        out += ['diffuse'] * ('+' in k)
    elif 'def2' in k:
        out = ['def2'] + ['madef2'] * k.startswith('ma-') + ['def2d'] * bool(re.search('p+d$', k))
    elif 'cc-p' in k:
        out = ['cc'] + ['ccp'] * any(13 <= z <= 18 for z in rows) + ['augcc'] * k.startswith(('aug', 'jul', 'jun', 'may'))
    elif k.startswith('lanl'):
        out = ['lanl1', 'lanl3'] if any(21 <= z <= 30 or 39 <= z <= 48 or 57 <= z <= 80 for z in rows) else ['lanl2']
    elif k.startswith('sdd'):
        out = ['sdd1', 'sdd2']
    elif re.match('s?v|tz', k):
        out = ['ahlrichs1', 'ahlrichs2']
    return out


def level_refs(j):
    """References for the method, the dispersion correction and the basis set of a job."""
    out = ['oniom'] * j.name.startswith('ONIOM') + (METHODS[j.key][2].split() if j.key else [])
    out += {'D2': ['b97d'], 'D3': ['d3'], 'D3(BJ)': ['d3', 'd3bj'], 'D4': ['d4']}.get(j.disp, [])
    if '/' in level_text(j, False):
        for name, el in j.basis_by or [(j.basis, {a[0] for a in j.atoms})]:
            out += basis_refs(name, el)
    return out


SOLVENT_REFS = {'SMD': ['smd'], 'CPCM': ['cpcm1', 'cpcm2'], 'IEFPCM': ['iefpcm', 'iefpcm2'], 'COSMO': ['cosmo'], 'ALPB': ['alpb'], 'GBSA': ['alpb']}


def program_refs(j):
    name = j.program.split()[0]
    if name == 'ORCA':
        return {'4': ['orca1', 'orca4'], '5': ['orca2020', 'orca5'], '6': ['orca2020', 'orca6']}.get(j.version[:1], ['orca1'])
    if name == 'Gaussian':
        return ['gaussian:' + (j.citation or 'Frisch, M. J.; Trucks, G. W.; Schlegel, H. B.; Scuseria, G. E.; Robb, M. A.; Cheeseman, J. R.; et al. *%s%s*; '
                               'Gaussian, Inc.: Wallingford, CT.' % (j.program, ', ' + j.version if j.version else ''))]
    return {'NWChem': ['nwchem'], 'Psi4': ['psi4'], 'QUICK': ['quick', 'quick2'], 'xTB': ['xtb']}[name]


def spans(numbers):
    """[1, 2, 3, 5] -> '1–3,5'"""
    out, run = [], []
    for n in sorted(set(numbers)) + [None]:
        if run and n != run[-1] + 1 if n is not None else run:
            out.append(str(run[0]) if len(run) == 1 else '%d%s%d' % (run[0], ',' if len(run) == 2 else '–', run[-1]))
            run = []
        run.append(n)
    return ','.join(out)


def chem(formula, charge=0):
    return re.sub(r'(\d+)', r'_{\1}', formula) + ('^{%s%s}' % (abs(charge) if abs(charge) > 1 else '', '+' if charge > 0 else '−') if charge else '')


class Doc:
    """The paper: blocks of text, figures and tables, ready for any output format."""

    def __init__(self, project):
        self.p, self.blocks, self.marks, self.cited, self.keys, self.figures = project, [], Marks(), [], [], []
        self.tables = 0

    def cite(self, *keys):
        numbers = []
        for k in keys:
            if k not in self.keys:
                self.keys.append(k)
            numbers.append(self.keys.index(k) + 1)
        self.cited = sorted(set(self.cited) | set(numbers))
        return '^{%s}' % spans(numbers) if numbers else ''

    def add(self, *block):
        self.blocks.append(block)

    def num(self, x, digits=1):
        return self.marks.mark(x, show(x, digits))

    def figure(self, f, caption, prefix=''):
        n = 1 + sum(x[1] == prefix for x in self.figures)
        self.figures.append((f, prefix, n))
        self.add('fig', '%s%d' % (prefix, n), f, caption)

    def table(self, caption, head, rows, note='', wide=False, prefix=''):
        self.tables += 1
        n = 1 + sum(b[0] == 'tab' and b[1][:1] == ('S' if prefix else b[1][:1]) and b[1].startswith('S') == bool(prefix) for b in self.blocks)
        self.add('tab', '%s%d' % (prefix, n), caption, head, rows, note, wide)

    def text(self):
        """The words alone, for a look in the terminal and for tests."""
        out = []
        for b in self.blocks:
            if b[0] == 'fig':
                out.append('Figure %s. %s' % (b[1], b[3]))
            elif b[0] == 'tab':
                out.append('Table %s. %s' % (b[1], b[2]))
                out += ['\t'.join(r) for r in [b[3]] + b[4]] + [b[5]]
            elif b[0] in ('li', 'refs'):
                out += b[1]
            elif b[0] == 'xyz':
                out += [x[0] for x in b[1]]
            elif len(b) > 1:
                out.append(b[1])
        return unmarked(plain('\n'.join(out)))

    def html(self):
        return render_html(self)


def join(items, last=' and '):
    items = list(items)
    return items[0] if len(items) == 1 else ', '.join(items[:-1]) + (',' if len(items) > 2 else '') + last + items[-1]


NUMBER = 'zero one two three four five six seven eight nine ten eleven twelve'.split()


def number(n):
    return NUMBER[n] if n < len(NUMBER) else str(n)


def count(n, noun):
    return '%s %s%s' % (number(n), noun, '' if n == 1 else 's')


def upper(s):
    return s[:1].upper() + s[1:]


def total(n, noun):
    """'Three conformers were', 'A total of 45 conformers were': the start of a sentence."""
    return (upper(count(n, noun)) if n < len(NUMBER) else 'A total of ' + count(n, noun)) + (' was' if n == 1 else ' were')


def solvent_words(s):
    if s.name:
        return s.name
    return 'a dielectric constant of %g' % s.eps if s.eps else 'the solvent'


def scheme(g):
    """Sets that share this are described together."""
    r = g.recipe
    return (g.level, g.energy, g.T, g.type == 'conformers', g.quasi_harmonic, g.standard_state, r and r.pair,
            tuple(sorted({(j.program, j.version) for s in g.basic() for j in s.jobs})), tuple(sorted({(s.core.charge, s.core.mult) for s in g.basic()}, key=str)))


def methods(d):
    """Computational details, written from what the outputs say."""
    groups = {}
    for g in d.p.sets:
        if g.recipe:
            groups.setdefault(scheme(g), []).append(g)
    for same in groups.values():
        g, out = same[0], []
        r, basic = g.recipe, [s for x in same for s in x.basic()]
        jobs = [j for s in basic for j in s.jobs]
        if len(groups) > 1:
            out.append('%s:' % join([x.name for x in same]))
        progs = {}
        for j in jobs:
            progs.setdefault(j.program, {})[j.version] = j
        named = []
        for prog, v in progs.items():
            versions = ' and '.join(sorted(x for x in v if x))
            refs = list(dict.fromkeys(k for j in v.values() for k in program_refs(j)))
            if len(refs) > 1 and refs[0].startswith('gaussian:'):
                refs = refs[:1]
            named.append('%s%s%s' % (prog, (' (%s)' if 'Rev' in versions else ' %s') % versions if versions else '', d.cite(*refs)))
        out.append('All calculations were carried out with %s.' % join(named))

        def level(j, solvent=True):
            words = level_text(j, False) + d.cite(*level_refs(j))
            if solvent and j.solvent:
                words += ' level with the %s model%s for %s' % (j.solvent.model, d.cite(*SOLVENT_REFS.get(j.solvent.model.upper(), [])), solvent_words(j.solvent))
            else:
                words += ' level'
            return words

        geom, best = r.sample[r.geom] if r.geom else None, r.sample[r.energy]
        core = [s.core for s in basic]
        states = {(c.charge or 0, c.mult or 1) for c in core}
        if len(states) == 1 and states != {(0, 1)}:
            q, m = next(iter(states))
            out.append('The total charge is %s and the spin multiplicity %d.' % (show(q, 0) if q <= 0 else '+%d' % q, m))
        told = False                                             # whether the level of the frequencies has been named
        if geom and geom.recipe:
            out.append('Structures, frequencies and energies follow the %s recipe.' % level(geom).replace(' level', ''))
        elif any(j.opt for j in jobs) and geom:
            told = r.geom == r.corr
            out.append('Structures were optimised at the %s.' % level(geom))
            fixed = sorted({j.frozen for j in jobs if j.opt and j.frozen})
            if fixed:
                out.append('%s atom%s held fixed.' % (upper(join([number(n) for n in fixed], ' or ')), ' was' if fixed == [1] else 's were'))
        freq = [c for c in core if c.freq]
        if freq and g.energy != 'E':
            got = {'E0': 'zero-point energies', 'H': 'enthalpies', 'G': 'Gibbs energies'}[g.energy]
            at = '' if g.energy == 'E0' else ' at %s K and %s atm' % ('%.2f' % g.T if g.T % 1 else '%.0f' % g.T, ' or '.join('%g' % x for x in g.pressures))
            low = ', with low modes treated by the quasi-rigid-rotor harmonic-oscillator approximation%s' % d.cite('qrrho') \
                if g.energy == 'G' and (all(c.qrrho for c in freq) or g.quasi_harmonic) else ''
            out.append('%s the %s%s%s.' % ('The same recipe gives' if geom and geom.recipe else 'Harmonic frequencies at the %s gave' % (
                'same level' if told or not r.corr else level(r.sample[r.corr])), got, at, low))
            if not any(modes_left(s) for s in basic if s.freqs):
                minima, ts = (sum(s.ts == x for s in basic) for x in (False, True))
                a = 'Minima have no imaginary mode' if minima > 1 else 'The minimum has no imaginary mode'
                b = 'transition states have one' if ts > 1 else 'the transition state has one'
                out.append((a + (' and ' + b if ts else '') if minima else upper(b) + ' imaginary mode') + '.')
            elif g.energy == 'E0' and any(modes_left(s) >= 3 for s in basic):
                out.append('The fixed atoms leave several imaginary modes, so enthalpies and entropies were not used.')
        pairs_ = [s.label for s in basic if any(j.counterpoise for j in s.jobs)]
        if pairs_:
            out.append('The energ%s of %s %s corrected for the basis set superposition error by the counterpoise method.%s' % (
                'y' if len(pairs_) == 1 else 'ies', listed(pairs_), 'is' if len(pairs_) == 1 else 'are', d.cite('bsse')))
        if r.energy != r.geom:
            out.append('%s energies were calculated at the %s%s.' % ('Electronic' if geom else 'Single-point', level(best), ' on these structures' if geom else ''))
        if r.pair:
            a = r.sample[r.pair[0]]
            out.append('Solvation energies are the differences between single points with the %s model%s for %s and in the gas phase at the %s.' % (
                a.solvent.model, d.cite(*SOLVENT_REFS.get(a.solvent.model.upper(), [])), solvent_words(a.solvent),
                level(r.sample[r.pair[1]], False)))
        if r.energy != r.corr or r.pair:
            extra = {'E': [], 'E0': ['the zero-point energy'], 'H': ['the thermal correction to the enthalpy'], 'G': ['the thermal correction to the Gibbs energy']}[g.energy]
            parts = ['the electronic energy'] + ['the solvation energy'] * bool(r.pair) + extra
            if len(parts) > 1:
                out.append('Reported %s are the sum of %s.' % ('energies' if g.energy in ('E', 'E0') else ENERGIES[g.energy].replace('y', 'ies'), join(parts)))
        by_hand = [y.label for x in same for s in x.states for y in s.parts + [s] if x.energy in y.typed and not y.parts]
        if by_hand:
            name = ENERGIES[g.energy]
            out.append('The %s of %s entered by hand.' % (plural(name) if len(by_hand) > 1 else name, listed(by_hand) + (' were' if len(by_hand) > 1 else ' was')))
        if g.standard_state == '1 M' and g.energy == 'G':
            out.append('Gibbs energies refer to a standard state of 1 M.')
        if g.type == 'conformers' and len(g.states) > 1:
            out.append('Populations are Boltzmann weights at %s K.' % ('%.2f' % g.T if g.T % 1 else '%.0f' % g.T))
            twice = [s.label for s in g.states if s.weight != 1]
            if twice:
                out.append('A weight of %s was used for %s.' % (' or '.join(sorted({'%g' % s.weight for s in g.states if s.weight != 1})), listed(twice)))
        d.add('p', ' '.join(out))


def quantity(g):
    """The words for the reported energy."""
    return {'E': 'electronic energy', 'E0': 'energy', 'H': 'enthalpy', 'G': 'Gibbs energy'}[g.energy]


def columns(g):
    """Energies every state of the set has, the reported one included."""
    keep = [a for a in ('E', 'E0', 'H', 'G') if all(getattr(s, a) is not None for s in g.states)]
    if any(modes_left(s) >= 3 for s in g.basic()):
        keep = [a for a in keep if a in ('E', 'E0') or a == g.energy]
    return keep


def relative(g, s, a):
    if a == g.energy:
        return s.dE
    ref, f = next(x for x in g.states if x.label == g.reference), UNITS[g.unit]
    v, r = getattr(s, a), getattr(ref, a)
    return Num((v - r) * f, None, '(%s) × %.4f' % (minus(s, ref), f) if s is not ref else 'zero of the scale', (v, r) if s is not ref else (v,))


def decimals(g):
    """Decimals of relative energies: two for conformers that lie close together."""
    close = g.type in ALIKE and max(s.dE for s in g.states) * EH_KCAL / UNITS[g.unit] < 10
    return {'eV': 2, 'meV': 0}.get(g.unit, 2 if close else 1)


SIGN = {'E': 'Δ*E*', 'E0': 'Δ(*E* + ZPE)', 'H': 'Δ*H*', 'G': 'Δ*G*'}
LONG = 40                                                   # rows that still fit on a page


def conformer_table(d, g, states, which='', prefix=''):
    cols, digits, shares = columns(g), decimals(g), g.type == 'conformers'
    d.table('Relative energies%s in %s%s%s.' % (' of ' + g.name if len(d.p.sets) > 1 else '', g.unit, ' and populations in %' * shares, which),
            [upper(g.noun)] + [SIGN[a] for a in cols] + ['Population'] * shares,
            [[s.label] + [d.num(relative(g, s, a), digits) for a in cols] + ([d.marks.mark(s.share, percent(s.share))] if shares else []) for s in states], prefix=prefix)


def results(d, g, many):
    """Figures, tables and sentences for one set."""
    n, marks = d.num, d.marks
    digits = decimals(g) if g.states[0].dE is not None else 1
    figs = {f.kind: f for f in figures(g, marks)}
    tab = 1 + sum(b[0] == 'tab' and not b[1].startswith('S') for b in d.blocks)
    fig = 1 + sum(not x[1] for x in d.figures)
    if many:
        d.add('h2', g.name)
    out = []
    byname = {s.label: s for s in g.states}
    if g.type == 'reaction' and len(g.states) > 1:
        ref = byname[g.reference]
        goal = lambda s: 'The %s of %s is %s %s %s that of %s.' % (quantity(g), s.label, marks.mark(s.dE, show(abs(s.dE), digits)), g.unit, 'below' if s.dE < 0 else 'above', ref.label)
        out.append('Figure %d shows the %s profile and Table %d the relative energies.' % (fig, quantity(g), tab))
        paths, tops, ends = [x for x in g.paths() if len(x[1]) > 1], g.tops(), []
        if len(tops) > 1:
            out.append('The highest points along the %s pathways are %s.' % (number(len(paths)), join(
                ['%s (%s%s)' % (s.label, n(s.dE, digits), ' ' + g.unit if s is tops[-1] else '') for s in tops])))
        elif tops[0] is not ref:
            out.append('The highest point is %s, %s %s above %s.' % (tops[0].label, n(tops[0].dE, digits), g.unit, ref.label))
        for name, path in paths:
            climb, i, j = max((q.dE - p.dE, i, j) for i, p in enumerate(path) for j, q in enumerate(path) if i < j)
            p, q, top = path[i], path[j], max(path, key=lambda s: s.dE)
            if climb > 0 and (p, q) != (ref, top):
                rise = Num(climb, None, minus(q, p), (q.dE, p.dE))
                out.append('%she largest climb is %s %s, from %s to %s.' % (('Along the %s path t' if len(name) > 1 else 'Along path %s t') % name if name else 'T', n(rise, digits), g.unit, p.label, q.label))
            if path[-1] not in ends + [ref, top] and not path[-1].ts:
                ends.append(path[-1])
        if len(ends) > 2:
            out.append('The %s of %s are %s %s relative to %s.' % (plural(quantity(g)), join([s.label for s in ends]), join([n(s.dE, digits) for s in ends]), g.unit, ref.label))
        else:
            out += [goal(s) for s in ends]
        modes = [(s, min(s.freqs)) for s in g.states if s.ts and s.freqs and min(s.freqs) < 0]
        if modes:
            out.append('The %simaginary mode%s of %s %s %s cm^{−1}.' % (
                'strongest ' if any(modes_left(s) for s, _ in modes) else '', '' if len(modes) == 1 else 's', join([s.label for s, _ in modes]),
                'is' if len(modes) == 1 else 'are', join([marks.mark(f, '%.0fi' % -f) for _, f in modes])))
        cols = columns(g)
        rows = [[s.label] + [n(relative(g, s, a), digits) for a in cols] for s in g.states]
        head = ['State'] + [SIGN[a] for a in cols]
        if modes:
            head.append('*ν*^{‡} (cm^{−1})')
            shown = dict((id(s), marks.mark(f, '%.0fi' % -f)) for s, f in modes)
            rows = [r + [shown.get(id(s), '')] for r, s in zip(rows, g.states)]
        d.add('p', ' '.join(out))
        d.figure(figs['profile'], '%s profile%s relative to %s%s.' % (upper(quantity(g)), ' of ' + g.name if many else '', ref.label,
                                                                    '' if g.energy in ('E', 'E0') or g.T is None else ' at %g K' % g.T))
        d.table('Relative energies%s in %s.' % (' of ' + g.name if many else '', g.unit), head, rows)
    elif g.type in ALIKE and len(g.states) > 1:
        low, shares, noun = sorted(g.states, key=lambda s: s.value), g.type == 'conformers', g.noun
        some = low[:25] if len(low) > LONG else low
        out.append('Figure %d and Table %d give the relative energies%s of %s%s.' % (
            fig, tab, ' and populations' * shares, 'the %d lowest of ' % len(some) if some is not low else '', count(len(low), noun)))
        if some is not low:
            out.append('The Supporting Information lists all of them.')
        out.append('The lowest %s is that of %s%s.' % (quantity(g), low[0].label, ', with a population of %s%% at %g K' % (marks.mark(low[0].share, percent(low[0].share)), g.T) if shares else ''))
        if len(low) > 1:
            nxt = low[1:3]
            out.append('Next %s %s at %s %s.' % ('is' if len(nxt) == 1 else 'are', join([s.label for s in nxt]), join([n(s.dE, digits) for s in nxt]), g.unit))
        total, k = 0., 0
        for k, s in enumerate(sorted(low, key=lambda s: -s.share) if shares else (), 1):
            total += s.share
            if total >= .9:
                break
        if 1 < k < len(low):
            out.append('The %s most populated conformers make up %s%% of the ensemble.' % (number(k), percent(total)))
        d.add('p', ' '.join(out))
        d.figure(figs['conformers'], '%s relative to the lowest %s%s%s%s.' % (
            upper(quantity(g)).replace('ergy', 'ergies') if g.energy != 'H' else 'Enthalpies', noun, ' of ' + g.name if many else '', ', and Boltzmann populations' * shares,
            '' if len(g.states) <= 25 else ' of the 25 lowest %ss' % noun + ('; Table %d lists all' % tab if some is low else '')))
        conformer_table(d, g, [s for s in g.states if s in some], ' of the 25 lowest %ss' % noun if some is not low else '')
    else:
        ev = lambda x: marks.mark(Num(x * EH_EV, None, '× %.4f' % EH_EV, (x,)), show(x * EH_EV, 2))
        if len(g.states) == 1:
            s = g.states[0]
            j = s.core
            rows = [['Formula', chem(j.formula, j.charge or 0) if j else ''], ['Level', g.level.replace('//', ' // ')]] if j else []
            for a, name in (('E', '*E* (hartree)'), ('E0', '*E* + ZPE (hartree)'), ('H', '*H* (hartree)'), ('G', '*G* (hartree)')):
                if getattr(s, a) is not None:
                    rows.append([name, n(getattr(s, a), 6)])
            if g.job(s) and g.job(s).homo is not None:
                rows += [['HOMO (eV)', ev(g.job(s).homo)], ['LUMO (eV)', ev(g.job(s).lumo)]]
            if j and j.freqs:
                rows.append(['Lowest mode (cm^{−1})', n(min(j.freqs), 0)])
            d.add('p', 'Table %d lists the calculated values for %s.' % (tab, s.label))
            d.table('Calculated values for %s.' % s.label, ['Quantity', 'Value'], rows)
        else:
            cols = [a for a in ('E', 'G') if all(getattr(s, a) is not None for s in g.states)]
            orbitals = [g.job(s) for s in g.states]
            orb = all(j and j.homo is not None for j in orbitals)
            rows = [[s.label, chem(*s.key)] + [n(getattr(s, a), 6) for a in cols] +
                    ([ev(j.homo), ev(j.lumo), show((j.lumo - j.homo) * EH_EV, 2)] if orb else []) for s, j in zip(g.states, orbitals)]
            d.add('p', 'Table %d lists the energies of %s.' % (tab, count(len(rows), 'molecule')))
            d.table('Energies in hartree%s.' % ('; orbital energies in eV' if orb else ''), ['Molecule', 'Formula'] + ['*%s*' % a for a in cols] + (['HOMO', 'LUMO', 'Gap'] if orb else []),
                    rows, wide=True)
    if 'structures' in figs:
        made = 'stroke-dasharray' in figs['structures'].svg
        some = '' if len(drawn(g)) <= DRAWN else ' of the %d lowest %ss' % (DRAWN, g.noun) if g.type in ALIKE else ' of the first %d structures' % DRAWN
        d.figure(figs['structures'], ('Structures%s%s%s.' % (some, ' of ' + g.name if many else '', '; the numbers are relative energies in ' + g.unit if g.states[0].dE is not None else '')) +
                 (' Dashed lines are bonds being formed or broken, with lengths in Å.' if made else ''))
    if 'spectrum' in figs:
        d.figure(figs['spectrum'], 'Calculated infrared spectrum%s. Harmonic wavenumbers without scaling, Lorentzian width 16 cm^{−1}.' % (
            ', averaged over the conformer populations' if len(g.states) > 1 else ''))


def spread(y):
    """(mean, standard deviation, lowest, highest) of a column, as numbers with their source."""
    some = [y.values[k] for k in y.rows]
    ends, where, mean = (y.num(y.rows[0]), y.num(y.rows[-1])), '%d values in lines %d to %d' % (len(some), y.table.at[y.rows[0]], y.table.at[y.rows[-1]]), math.fsum(some) / len(some)
    sd = math.sqrt(math.fsum((v - mean) ** 2 for v in some) / max(1, len(some) - 1))
    low, high = (y.num(f(y.rows, key=lambda k: y.values[k])) for f in (min, max))
    return Num(mean, None, 'mean of ' + where, ends), Num(sd, None, 'standard deviation of ' + where, ends), low, high


def with_unit(y, text):
    return text + ('' if y.unit in ('', '°', '%') else ' ') + y.unit


def at_x(y, k):
    """The place of a value on its axis: '2.25 Å', or 'CV = 2.25' and 'residue 40' without a unit."""
    if y.over:
        return ' and '.join('%s = %s' % (c.word, with_unit(c, c.text(k))) for c in (y.x, y.over))
    return with_unit(y.x, y.x.text(k)) if y.x.unit else '%s%s%s' % (y.x.word, ' ' if y.x.word in COMMON else ' = ', y.x.text(k))


def above(y, a, b, mark):
    """The height of row b above row a."""
    v = Num(y.values[b] - y.values[a], None, 'difference between %s and %s' % (at_x(y, b), at_x(y, a)), (y.num(b), y.num(a)), y.unit)
    return mark(v, with_unit(y, y.show(abs(v))))


def map_words(y, mark):
    """The minima of a map and the passes between them, or its highest and lowest value if it shows no energy."""
    if not y.basins:
        return value_words(y, mark, True)
    names_, (a, *_) = dict(zip((k for k, *_ in y.basins), 'ABCDE')), y.basins[0]
    out = ['The %s lies at %s.' % ('lowest minimum, A,' if len(y.basins) > 1 else 'minimum', at_x(y, a))]
    for k, way, to in y.basins[1:3]:
        out.append('Minimum %s, at %s, lies %s above A%s.' % (names_[k], at_x(y, k), above(y, a, k, mark), '' if way is None else ', and the lowest pass %s, at %s, lies %s above A' % (
            'between them' if to == a else 'from there to ' + names_[to], at_x(y, way), above(y, a, way, mark))))
    return ' '.join(out)


def curve_words(y, turns, mark):
    """What a curve says: the height of its maximum, the depth of its minimum, or how far it rises."""
    say, at, between = lambda k: mark(y.num(k), with_unit(y, y.text(k))), lambda k: at_x(y, k), lambda a, b: above(y, a, b, mark)
    tops, lows = [t for t in turns if t.word == 'Maximum'], [t for t in turns if t.word == 'Minimum']
    if not turns:
        same = len({y.text(k) for k in y.rows}) == 1
        return '%s is %s throughout.' % (y.name, say(y.rows[0])) if same else ''
    if len(turns) == 2 and not lows + tops or len(turns) == 2 and len(lows) == 1 and not tops:
        a, b = turns
        return '%s %s from %s at %s to %s at %s.' % (y.name, 'rises' if b.sign > a.sign else 'falls', say(a.row), at(a.row), say(b.row), at(b.row))
    if full_turn(y):
        a, b = min(lows, key=lambda t: y.values[t.row]), max(tops, key=lambda t: y.values[t.row])
        return 'The %smaximum%s at %s%s lies %s above the %sminimum%s at %s.' % (
            'highest ' * (len(tops) > 1), ',' * (len(tops) > 1), at(b.row), ',' * (len(tops) > 1), between(a.row, b.row), 'lowest ' * (len(lows) > 1), ',' * (len(lows) > 1), at(a.row))
    name = lambda t: 'the %s at %s' % (t.word.lower(), at(t.row))
    if len(turns) == 3:                                         # one maximum between two minima, or a well between two ends
        a, t, b = turns
        way = 'above' if t.sign > 0 else 'below'
        return 'The %s at %s lies %s %s %s and %s %s %s.' % (t.word.lower(), at(t.row), between(a.row, t.row), way, name(a), between(b.row, t.row), way, 'that at ' + at(b.row) if a.word == b.word else name(b))
    height = lambda x: y.values[x[1].row] - y.values[x[0].row]
    a, b = max(((a, b) for n, a in enumerate(turns) for b in turns[n + 1:]), key=height)
    c, e = max(((a, b) for n, b in enumerate(turns) for a in turns[n + 1:]), key=height)
    return 'The largest rise along %s is %s, from %s to %s, and in the opposite direction %s, from %s to %s.' % (
        y.x.word, between(a.row, b.row), name(a), name(b), between(c.row, e.row), name(c), name(e))


def value_words(y, mark, curve=False):
    """The highest and the lowest value of a column, with the names they belong to or their places on the axis of a curve."""
    where, say = lambda k: 'at ' + at_x(y, k) if curve else 'for ' + y.x.cells[k], lambda k: mark(y.num(k), with_unit(y, y.text(k)))
    low, high = (f(y.rows, key=lambda k: y.values[k]) for f in (min, max))
    if len(y.rows) == 1:
        return '%s is %s %s.' % (y.name, say(low), where(low)) if curve else '%s of %s is %s.' % (y.name, y.x.cells[low], say(low))
    if y.text(low) == y.text(high):
        return '%s is %s in all rows.' % (y.name, say(low))
    pair = [('lowest', low), ('highest', high)]
    (a, i), (b, j) = pair if abs(y.values[low]) > abs(y.values[high]) else pair[::-1]
    return 'The %s %s is %s, %s, and the %s %s, %s.' % (a, y.word, say(i), where(i), b, say(j), where(j))


TOLD = (r'(?i).*\b(exp|exptl|expt|meas|obs|ref)[a-z]*\b.*|.*실험.*', r'(?i).*\b(calc|pred|theor|comp|dft|model|fit|fep|sim)[a-z]*\b.*|.*계산.*')          # measured, calculated


def comparable(x, y):
    """Whether two columns are the same quantity from two sources, so that their differences mean something."""
    if x.unit != y.unit or not y.rows:
        return False
    pairs = [(x.values[k], y.values[k]) for k in y.rows]
    lo, hi = zip(*[(min(v), max(v)) for v in zip(*pairs)])
    return min(hi) - max(lo) > .3 * (max(hi) - min(lo)) and bool(x.unit or all(any(re.fullmatch(w, c.name) for w in TOLD) for c in (x, y)))


def extremes(t, mark):
    """The highest and the lowest value of all columns, if these can be compared."""
    if len({y.unit for y in t.ys}) > 1 or not t.ys[0].unit and not numbered(t.ys):
        return ''
    all_ = [(y.values[k], n, k) for n, y in enumerate(t.ys) for k in y.rows]

    def say(place):
        y, k = t.ys[place[1]], place[2]
        return '%s (%s, %s)' % (mark(y.num(k), with_unit(y, y.text(k))), y.word, 'at ' + at_x(y, k) if t.kind == 'line' else 'for ' + y.x.cells[k])

    low, high = (f(all_, key=lambda x: x[0]) for f in (min, max))
    pair = [('lowest', low), ('highest', high)]
    (a, i), (b, j) = pair if abs(low[0]) > abs(high[0]) else pair[::-1]
    return 'The %s of all values is %s, and the %s is %s.' % (a, say(i), b, say(j)) if low[0] < high[0] else ''


def agreement(y):
    """(correlation coefficient or None, mean absolute difference or None, row of the largest)"""
    a, b = [y.x.values[k] for k in y.rows], [y.values[k] for k in y.rows]
    ends, n = (y.num(y.rows[0]), y.num(y.rows[-1])), len(a)
    ma, mb = math.fsum(a) / n, math.fsum(b) / n
    sa, sb = (math.fsum((v - m) ** 2 for v in c) for c, m in ((a, ma), (b, mb)))
    r = Num(math.fsum((v - ma) * (w - mb) for v, w in zip(a, b)) / math.sqrt(sa) / math.sqrt(sb), None, 'correlation coefficient of %d values' % n, ends) if n > 2 and sa > 0 and sb > 0 else None
    if not comparable(y.x, y):
        return r, None, 0
    off = {k: abs(y.values[k] - y.x.values[k]) for k in y.rows}
    return r, Num(math.fsum(off.values()) / n, None, 'mean of %d absolute differences' % n, ends, y.unit), max(off, key=off.get)


def findings(t, mark):
    """The sentences that a figure from a table deserves."""
    out, many = [], len(t.ys) > 3
    if t.over:
        return ' '.join(re.sub('^The ', 'For %s, the ' % y.word if len(t.ys) > 1 else 'The ', map_words(y, mark)) for y in t.ys[:3])
    if t.kind == 'line':
        for y, turns in zip(t.ys, t.turns):
            text = curve_words(y, turns, mark)
            if text:
                out.append(text if len(t.ys) == 1 or text.startswith(y.name) else 'For %s, %s' % (y.word, text[:1].lower() + text[1:]))
        if t.timed and len(t.ys) < 5:
            some = ['%s ± %s for %s' % (mark(m, y.show(m)), with_unit(y, mark(sd, y.show(sd))), y.word) for y in t.ys if y.rows for m, sd, *_ in [spread(y)]]
            out.append('Mean and standard deviation are %s.' % (join(some) if len(t.ys) > 1 else some[0].rpartition(' for ')[0]))
        elif not t.turns and not t.timed:
            out += [extremes(t, mark)] if many else [value_words(y, mark, True) for y in t.ys]
    elif t.kind == 'points' and len(t.ys) == 1:
        y = t.ys[0]
        r, mean, k = agreement(y)
        if r is not None:
            out.append('The correlation coefficient is %s.' % mark(r, show(r, 2)))
        if mean is not None:
            most, label = Num(abs(y.values[k] - y.x.values[k]), None, 'difference between %s and %s' % (y.name, y.x.name), (y.num(k), y.x.num(k))), next((c.cells[k] for c in y.table.columns if not c.values), '')
            out.append('The mean absolute difference between %s and %s is %s, and the largest is %s, %s.' % (
                y.word, y.x.word, mark(mean, with_unit(y, y.show(mean))), mark(most, with_unit(y, y.show(most))), 'for ' + label if label else 'at %s = %s' % (y.x.word, with_unit(y.x, y.x.show(y.x.values[k])))))
    elif t.kind in ('bars', 'none'):
        out += [extremes(t, mark)] if many else [value_words(y, mark) for y in t.ys]
    return ' '.join(x for x in out if x)


def one_unit(ys):
    return ys[0].unit if len({y.unit for y in ys}) == 1 else ''


def of_what(t, ys):
    """'PMF for WT and K45A' if the curves have a quantity in common, else 'WT and K45A'"""
    return (in_text(t.axis) + ' for ' if t.axis and len(t.ys) > 1 else '') + listed([y.word for y in ys])


def summary(t, mark):
    """(caption, head, rows, note) of the table that sums the curves up, or None."""
    unit = one_unit(t.ys)
    head = t.ys[0].title if len(t.ys) == 1 else t.axis + (' (%s)' % unit if unit else '') if t.axis else unit
    name = lambda y: y.name if unit or not y.unit else y.title
    if t.over:
        rows, some = [], [y for y in t.ys if y.basins]
        for y in some:
            names_ = dict(zip((k for k, *_ in y.basins), 'ABCDE'))
            for n, (k, way, to) in enumerate(y.basins):
                kinds = [(names_[k], 'Minimum', k)] + [('', 'Pass from %s to %s' % (names_[k], names_.get(to, '')), way)] * (way is not None)
                rows += [[name(y) if not n + m else ''] * (len(some) > 1) + [a, b] + [mark(c.num(r), c.text(r)) for c in (y.x, y.over)] + [y.full(r, mark)] for m, (a, b, r) in enumerate(kinds)]
        return ('Minima of %s%s.' % (of_what(t, some), ',' * (len(some) > 1) + ' and the lowest passes between them' if any(len(y.basins) > 1 for y in some) else ''),
                [''] * (len(some) > 1) + ['', '', t.x.title, t.over.title, head or 'Value'], rows, '') if rows else None
    if t.turns:
        many = len(t.ys) > 1
        rows = []
        for y, turns in zip(t.ys, t.turns):
            for n, x in enumerate(turns):
                rows.append(['' if n else name(y)] * many + [x.word, mark(y.x.num(x.row), y.x.text(x.row)), y.full(x.row, mark)])
        if not rows:
            return None
        noisy = [y for y in t.ys if sum((a - b) * (b - c) < 0 for a, b, c in zip(*[[y.values[k] for k in y.rows][i:] for i in range(3)])) > sum(x.word in ('Maximum', 'Minimum') for x in turning_points(y))]
        note = 'Rises and falls of less than %s are not listed.' % with_unit(noisy[0], noisy[0].show(least_turn(noisy[0]))) if noisy else ''
        return 'Maxima and minima of %s.' % of_what(t, t.ys), [''] * many + ['', t.x.title, head or 'Value'], rows, note
    if t.kind == 'line' and t.timed:
        rows = [[name(y)] + [mark(v, y.show(v)) for v in spread(y)] for y in t.ys if y.rows]
        return 'Mean, standard deviation and range of %s.' % of_what(t, t.ys), [head if t.axis and len(t.ys) > 1 else unit, 'Mean', 'Standard deviation', 'Lowest', 'Highest'], rows, ''
    if t.kind == 'line':
        ends = [(y, [f(y.rows, key=lambda k: y.values[k]) for f in (min, max)]) for y in t.ys if y.rows]
        rows = [[name(y)] + [x for k in pair for x in (mark(y.num(k), y.text(k)), mark(y.x.num(k), y.x.text(k)))] for y, pair in ends]
        return 'Lowest and highest values of %s.' % of_what(t, t.ys), [head if t.axis and len(t.ys) > 1 else unit, 'Lowest', 'at ' + t.x.title, 'Highest', 'at ' + t.x.title], rows, ''
    if t.kind == 'points' and len(t.ys) > 1:
        rows = []
        for y in t.ys:
            r, mean, _ = agreement(y) if y.rows else (None, None, 0)
            rows.append([name(y), mark(r, show(r, 2)) if r is not None else '', mark(mean, y.show(mean)) if mean is not None else ''])
        some = any(r[2] for r in rows)
        return 'Agreement with %s.' % t.x.word, [unit, 'Correlation coefficient'] + ['Mean absolute difference'] * some, [r[:2 + some] for r in rows], ''
    return None


def value_table(t, mark, lines=False, most=500):
    """(head, rows, note) with the values themselves, next to the words that stand in the same rows: as many as a page has room for."""
    sheet, rows = t.sheets[0], filled(t.ys)
    note = 'The first %d of %d rows. ' % (most, len(rows)) * (len(rows) > most)
    rows = rows[:most]
    words_ = [c for c in sheet.columns if not c.values and c.at != t.x.at]
    first = [c for c in words_ if c.at < t.x.at and t.x.values]
    rest = [c for c in words_ if c not in first]

    wide = lambda title, cells: 8 + max(text_width(x, 7.5) for x in re.findall(r'[^\s/]+/?', title) + cells + [' '])
    room, ys = WIDE - sum(min(90, wide(c.name, [c.cells[k] for k in rows])) for c in words_ + [t.x]) - 25 * lines, []          # words go on in the next line
    for y in t.ys:
        room -= wide(y.title, ['' if y.values[k] is None else y.full(k, lambda v, text: text) for k in rows])
        if room < 0 and len(ys) > 2:
            note += 'The first %s of %s columns.' % (number(len(ys)), number(len(t.ys)))
            break
        ys.append(y)
    head = [c.name for c in first] + [t.x.title] + [y.title for y in ys] + [c.name for c in rest] + ['Line'] * lines
    x = lambda k: mark(t.x.num(k), t.x.text(k)) if t.x.values and t.x.values[k] is not None and t.kind in ('line', 'points') else t.x.cells[k]
    return head, [[c.cells[k] for c in first] + [x(k)] + ['' if y.values[k] is None else y.full(k, mark) for y in ys] + [c.cells[k] for c in rest] + [str(sheet.at[k])] * lines for k in rows], note.strip()


def plot_results(d, t, many):
    """Words, figure and tables for columns of numbers."""
    mark, f = d.marks.mark, draw_table(t, d.marks)
    fig, tab = 1 + sum(not x[1] for x in d.figures), 1 + sum(b[0] == 'tab' and not b[1].startswith('S') for b in d.blocks)
    tail = 1 + sum(b[0] == 'tab' and b[1].startswith('S') for b in d.blocks) + sum(len(x.later) for x in d.p.tables)
    if many:
        d.add('h2', t.name)
    names, n, short = listed([y.word for y in t.ys]), max(len(y.rows) for y in t.ys), summary(t, mark)
    small_ = n <= LONG
    if t.over:
        ends = lambda c: '%s to %s' % (c.show(min(c.values[k] for y in t.ys for k in y.rows)), with_unit(c, c.show(max(c.values[k] for y in t.ys for k in y.rows))))
        least, several = min(len(y.rows) for y in t.ys), len(t.ys) > 1 and t.axis
        text = 'Figure %d shows %s over %s and %s for %s, from %s.' % (
            fig, in_text(t.axis) if several else names, t.x.word, t.over.word,
            '%s, %s values each' % (names, number(n) if least == n else '%s to %s' % (number(least), number(n))) if several else number(n) + ' values',
            ends(t.x) + ' on both axes' if ends(t.x) == ends(t.over) else ends(t.x) + ' and from ' + ends(t.over))
    elif t.kind in ('line', 'points'):
        x, least = [y.x.values[k] for y in t.ys for k in y.rows], min(len(y.rows) for y in t.ys)
        text = 'Figure %d shows %s against %s for %s' % ((fig, names, t.x.word, number(n) + ' values') if len(t.ys) == 1 or not t.axis else (
            fig, in_text(t.axis), t.x.word, '%s, %s values each' % (names, number(n) if least == n else '%s to %s' % (number(least), number(n)))))
        text += (' from %s to %s' % (t.x.show(min(x)), with_unit(t.x, t.x.show(max(x)))) if t.kind == 'line' else '') + '.'
    elif f:
        text = 'Figure %d%s %s by %s%s.' % (fig, ' and Table %d show' % tab if small_ else ' shows', names, t.x.word, '' if small_ else ', and Table S%d lists the values' % tail)
    else:
        text = 'Table %s lists %s by %s.' % (tab if small_ else 'S%d' % tail, names, t.x.word)
    d.add('p', ' '.join(x for x in (text, findings(t, mark)) if x))
    if f:
        d.figure(f, caption_of(t))
        t.shown.append('Figure %d' % fig)
    if short:
        d.table(*short)
        t.shown.append('Table %d' % tab)
        tab += 1
    if t.over:                                                  # nobody reads a grid as a list
        return
    if small_ and t.kind != 'line':
        d.table('%s.' % t.name, *value_table(t, mark))
        t.shown.append('Table %d' % tab)
    elif t.kind != 'line' or small_ and len(t.sheets) == 1:
        t.later.append('%s, the values of Figure %d.' % (t.name, fig) if f else t.name + '.')


def leaves(x):
    """The numbers read from files that a value is made of."""
    if x.src:
        return [x]
    out = []
    for y in x.parts:
        out += [z for z in leaves(y) if not any(z is o for o in out)]
    return out


def terms(g, s):
    """(name, number, digits) for the pieces of a state's energy."""
    if not s.jobs:
        return [(a, s.value, 6 if s.value.how != 'typed in' else 2) for a in [g.energy]]
    r, c, typed = g.recipe, s.core, g.energy in s.typed
    j = next((x for x in s.jobs if level_key(x) == r.energy and x.freq), None) or r.have[r.energy].get(id(s))
    if typed and (g.energy == 'E' or s.E is None):              # the number does not come from the files
        return []
    out = [('*E*', j.E, 6)]
    if r.pair:
        a, b = (r.have[k][id(s)].E for k in r.pair)
        out += [('*E* (solvent)', a, 6), ('*E* (gas)', b, 6)]
    if typed:
        return out
    if g.energy != 'E':
        out.append(('ZPE', c.ZPE, 6))
    if g.energy in 'HG' and c.dH is not None:
        out.append(('*H* corr.', c.dH, 6))
    if g.energy == 'G':
        out.append(('*G* corr.', c.dG, 6))
    return [t for t in out if t[1] is not None]


def supporting(d):
    """Absolute energies, coordinates, the origin of every value, and what was not used."""
    n, p = d.num, d.p
    d.add('si', 'Supporting Information')
    shown = [(g, s) for g in p.sets for s in g.basic() if s.atoms]
    short = sum(len(s.atoms) + 2 for _, s in shown) <= 600
    if shown and not short:
        d.add('p', 'The coordinates of all %s are in structures.xyz.' % count(len(shown), 'structure'))
    for t in p.tables:
        for caption in t.later:
            d.table(caption, *value_table(t, d.marks.mark, True), prefix='S')
            t.shown.append('Table ' + d.blocks[-1][1])
    if p.tables:
        d.table('Files with the values of figures and tables.', ['Shown in', 'File', 'Lines', 'Columns'], [
            [', '.join(t.shown), place_of(Src(x.path, 0, ''), p), spans(x.at[k] for y in t.ys if y.table is x for k in y.rows if x.at[k]), ', '.join(used_columns(t, x))] for t in p.tables for x in t.sheets], prefix='S')
    for g in p.sets:
        if g.type in ALIKE and len(g.states) > LONG:
            conformer_table(d, g, g.states, prefix='S')
    for g in p.sets:
        basic = g.basic()
        if not basic:
            continue
        name = {'E': '*E*', 'E0': '*E* + ZPE', 'H': '*H*', 'G': '*G*'}[g.energy]
        head = [t[0] for t in max((terms(g, s) for s in basic), key=len)]
        head = head if head != ['*E*'] or g.energy == 'E' else head + ['']          # typed Gibbs energies need a column of their own
        spin = any(s.core.s2 for s in basic)
        def cell(x, k=6):
            src = [y.src for y in leaves(x)] if x is not None else []
            return '' if x is None else n(x, k) + ('~{%s:%d}' % (place_of(src[0], p), src[0].line) if len(src) == 1 else '')

        rows = []
        for s in basic:
            t = {a: cell(v, k) for a, v, k in terms(g, s)}
            row = [s.label] + [t.get(a, '') for a in head if a] + ([n(s.value, 6)] if len(head) != 1 or not t else [])
            if any(x.freqs for x in basic):
                row.append(cell(min(s.freqs) if s.freqs else None, 0))
            rows.append(row + ([cell(s.core.s2, 3)] if spin else []))
        d.table('Energies%s in hartree at %s, with the file and line of each value.' % (' of ' + g.name if len(p.sets) > 1 else '', g.level),
                ['State'] + [a for a in head if a] + ([name] if len(head) != 1 else []) + (['Lowest mode (cm^{−1})'] if any(x.freqs for x in basic) else []) + (['⟨*S*^{2}⟩'] if spin else []),
                rows, wide=True, prefix='S')
    checks = to_check(p)
    if checks:
        d.add('h2', 'Points to check')
        d.add('li', checks)
    if p.left:
        d.table('Files that were not used.', ['File', 'Reason'], [[place_of(Src(l.file, 0, ''), p), l.why + (' (line %d: %s)' % (l.src.line, l.src.text[:90]) if l.src else '')]
                                                                  for l in p.left], wide=True, prefix='S')
    if shown and short:
        d.add('h2', 'Cartesian coordinates')
        d.add('p', 'In ångström.')
        d.add('xyz', [((g.name + ', ' if len(p.sets) > 1 else '') + s.label, s.value, s.atoms) for g, s in shown])
    if d.blocks[-1][0] == 'si':                                 # nothing to support
        d.blocks.pop()


def to_check(p):
    parts = p.sets + p.tables
    return [('%s: ' % x.name if len(parts) > 1 else '') + c for x in parts for c in x.checks]


def used_columns(t, sheet):
    """The headings of the columns that a figure takes from a table, as they stand in the file."""
    used = [c for y in t.ys if y.table is sheet for c in (y.x.values, y.over and y.over.values, y.values, y.errors) if c]
    return [c.head or c.name for c in sheet.columns if any(c.values is x for x in used) or c.values is None and c.head == t.x.head]


def place_of(src, p):
    """File name as shown to the reader: relative to the folder."""
    root = getattr(p, 'root', '')
    name = os.path.relpath(src.file, root) if root and src.file.startswith(root + os.sep) else os.path.basename(src.file)
    return name.replace(os.sep, '/')


def auto_title(p):
    if not p.sets:
        names, more = [t.name for t in p.tables], len(p.tables) - 2
        names = names if more < 2 else names[:2] + [number(more) + ' more']
        return join(names) if len(names) == 1 or not any(' and ' in x for x in names) else '; '.join(names if more < 2 else names[:2] + ['and ' + names[2]])
    g = p.sets[0]
    if len(p.sets) > 1:
        return 'Calculated energies: %s' % join([x.name for x in p.sets][:4])
    what = chem(*g.states[0].key) if g.states[0].key[0] else ''
    if g.type in ALIKE and len(g.states) > 1:
        return '%ss of %s' % (upper(g.noun), what) if what and g.noun != 'state' else 'Relative energies of %s' % count(len(g.states), g.noun)
    if g.type == 'reaction' and len(g.states) > 1:
        return upper(quantity(g)) + ' profile' + (' of ' + what if what else '')
    return 'Calculated energies of %s' % (g.states[0].label if len(g.states) == 1 else count(len(g.states), 'molecule'))


def auto_abstract(d):
    out, sets = [], d.p.sets[:4]
    shared = len(sets) > 1 and len({g.level for g in sets}) == 1 and sets[0].level
    if shared:
        out.append('All energies were calculated at the %s level.' % shared)
    for g in sets:
        n, digits = d.num, {'eV': 2, 'meV': 0}.get(g.unit, 1)
        at = ' at the %s level' % g.level if g.level and not shared else ''
        lead = g.name + ': ' if len(d.p.sets) > 1 else ''
        if g.type == 'reaction' and len(g.states) > 1:
            tops, ways = g.tops(), [x for _, x in g.paths()]
            top, last = min(tops, key=lambda s: s.dE), g.states[-1]
            text = '%s calculated%s.' % (total(len(g.states), g.noun), at)
            if len(tops) > 1:
                text += ' Of the highest points along the %s pathways, %s is the lowest, %s %s %s %s.' % (
                    number(sum(len(x) > 1 for x in ways)), top.label, d.marks.mark(top.dE, show(abs(top.dE), digits)), g.unit, 'below' if top.dE < 0 else 'above', g.reference)
            elif top.label != g.reference:
                text += ' The highest, %s, lies %s %s above %s.' % (top.label, n(top.dE, digits), g.unit, g.reference)
            if last.label not in (g.reference, top.label) and not last.ts and all(x[-1] is last for x in ways):
                text += ' The %s of %s is %s %s %s that of %s.' % (quantity(g), last.label, d.marks.mark(last.dE, show(abs(last.dE), digits)), g.unit, 'below' if last.dE < 0 else 'above', g.reference)
        elif g.type in ALIKE and len(g.states) > 1:
            low = min(g.states, key=lambda s: s.value)
            text = '%s calculated%s. The most stable%s is %s%s.' % (
                total(len(g.states), g.noun), at, '' if g.energy != 'G' else ' by Gibbs energy', low.label,
                ', with a population of %s%% at %g K' % (d.marks.mark(low.share, percent(low.share)), g.T) if g.type == 'conformers' else '')
        else:
            text = '%s calculated%s.' % (total(len(g.states), 'structure'), at)
        out.append(lead + text)
    for t in d.p.tables[:4 - len(sets)]:
        text = findings(t, d.marks.mark)
        n = max(len(y.rows) for y in t.ys)
        out.append(('%s: ' % t.name if len(d.p.tables) + len(sets) > 1 else '') + (text or '%s %s given for %s %s of %s.' % (
            listed([y.word for y in t.ys]), 'is' if len(t.ys) == 1 else 'are', number(n), 'values' if t.x.values else 'entries', t.x.word)))
    return ' '.join(out)


def reference(key):
    if key.startswith('gaussian:'):
        return key[9:]
    who, title, journal, year, volume, pages, doi = REFS[key].split('|')
    return '%s%s %s. *%s* **%s**%s, %s. https://doi.org/%s' % (who, '' if who.endswith('.') else '.', title.rstrip('.'), journal, year, ', *%s*' % volume if volume else '', pages, doi)


def paragraphs(text):
    return [x.strip() for x in re.split(r'\n\s*\n', text) if x.strip()]


def compose(p):
    """Write the paper for a project."""
    d, spec = Doc(p), p.spec
    for t in p.tables:
        t.shown, t.later = [], []                               # where it is found: in the paper, and what the supporting information adds
    d.add('title', spec.get('title') or auto_title(p))
    for k in ('authors', 'affiliation'):
        if spec.get(k):
            d.add(k, spec[k])
    d.add('abstract', spec.get('abstract') or auto_abstract(d))
    if spec.get('introduction'):
        d.add('h1', 'Introduction')
        for x in paragraphs(spec['introduction']):
            d.add('p', x)
    if any(g.recipe for g in p.sets) or spec.get('methods'):
        d.add('h1', 'Computational methods')
        methods(d)
        for x in paragraphs(spec.get('methods', '')):
            d.add('p', x)
    d.add('h1', 'Results and discussion' if spec.get('discussion') else 'Results')
    for g in p.sets:
        results(d, g, len(p.sets) + len(p.tables) > 1)
    for t in p.tables:
        plot_results(d, t, len(p.sets) + len(p.tables) > 1)
    for k, name in (('discussion', ''), ('conclusion', 'Conclusion'), ('acknowledgments', 'Acknowledgments')):
        if spec.get(k):
            if name:
                d.add('h1', name)
            for x in paragraphs(spec[k]):
                d.add('p', x)
    if d.keys:
        d.add('h1', 'References')
        d.add('refs', [reference(k) for k in d.keys])
    supporting(d)
    return d

# ---------------------------------------------------------------- HTML, also the source of the PDF

STYLE = '''
:root{--ink:#191919;--grey:#666;--hair:#c2c2c2;--blue:#257de0}
*{box-sizing:border-box}
body{margin:0;background:#fff;color:var(--ink);font:9.6pt/1.36 "Times New Roman",Times,"Liberation Serif",serif}
main{margin:0 auto}
h1,h2,h3,.authors,.affiliation,figcaption,.cap,table,.xyz,.note{font-family:Arial,Helvetica,"Liberation Sans",sans-serif}
h1{font-size:17pt;line-height:1.22;margin:0 0 7pt;text-wrap:balance}
h2{font-size:10.5pt;margin:11pt 0 3pt;break-after:avoid}
h3{font-size:9.2pt;margin:8pt 0 2pt;break-after:avoid}
.authors{font-size:10pt;margin:0 0 2pt}
.affiliation{font-size:8.6pt;color:var(--grey);margin:0 0 4pt}
.abstract{margin:9pt 0 14pt;padding:7pt 0 8pt;border:solid var(--hair);border-width:.75pt 0}
.abstract b{font-family:Arial,Helvetica,"Liberation Sans",sans-serif;font-size:8.6pt;margin-right:5pt}
.cols{column-count:2;column-gap:7mm}.one{column-count:1}
.cols>:first-child{margin-top:0}.wide+.cols{margin-top:14pt} /* the second column begins without a margin */
p{margin:0 0 5pt;text-align:justify;hyphens:auto;orphans:2;widows:2}
sup,sub{font-size:72%;line-height:0}
figure,.tab{margin:7pt 0 9pt;break-inside:avoid}
.si .tab,.tab.long{break-inside:auto}
@supports (-webkit-nbsp-mode:space){.cols>:last-child{margin-bottom:0;padding-bottom:9pt}} /* Safari: a margin at the end leaves the second column half empty */
@supports (-moz-appearance:none){.cols .long table,.cols .long thead,.cols .long tbody{display:block}.cols .long tr{display:grid;grid-template-columns:var(--w)}.cols .long thead tr{align-items:end}} /* Firefox breaks no table between two columns */
svg{display:block;max-width:100%;height:auto;margin:0 auto}
figcaption,.cap{font-size:8pt;line-height:1.32;margin:5pt 0 0}
.cap{margin:0 0 3pt;break-after:avoid}
table{border-collapse:collapse;width:100%;font-size:7.9pt;line-height:1.3;border:solid var(--ink);border-width:1pt 0;font-variant-numeric:tabular-nums}
th{border-bottom:.6pt solid var(--ink);font-weight:bold;vertical-align:bottom}
th,td{padding:1.7pt 4pt;text-align:right}
td{vertical-align:top}
th:first-child,td:first-child,.l{text-align:left}
td.l{overflow-wrap:break-word}
small{display:block;font-size:82%;line-height:1.2;color:var(--grey);overflow-wrap:anywhere}
td nobr{display:inline-block;max-width:120mm;white-space:normal;overflow-wrap:break-word}td small nobr{display:inline;overflow-wrap:anywhere} /* a table must stay on the page */
tr{break-inside:avoid}
.note{font-size:7.4pt;color:var(--grey);margin:2pt 0 0}
ul{margin:0 0 6pt;padding-left:11pt}
li{margin:0 0 2pt}
ol{margin:0;padding-left:16pt;font-size:8.6pt;line-height:1.3}
ol li{margin:0 0 2.5pt;padding-left:2pt;overflow-wrap:anywhere;break-inside:avoid}
a{color:inherit;text-decoration:none}
.si{break-before:page}
.si table{font-size:7.2pt}
.xyz{column-count:3;column-gap:5mm;font-size:6.6pt;line-height:1.28}
.xyz pre{font:inherit;font-variant-numeric:tabular-nums;margin:0;tab-size:9ch;white-space:pre}
.xyz b{display:block}
.xyz span{display:block;break-inside:avoid}
.xyz span:last-child{padding-bottom:7pt}
#from{position:absolute;z-index:9;max-width:min(520px,92vw);background:#fff;border:1px solid var(--hair);border-radius:6px;box-shadow:0 6px 22px rgba(0,0,0,.14);
padding:9px 12px;font:12px/1.45 Arial,Helvetica,sans-serif;text-align:left}
#from[hidden]{display:none}
#from b{font-weight:600}
#from div{margin-top:7px;color:#1757ac;overflow-wrap:anywhere}
#from p{display:grid;grid-template-columns:5.5ch minmax(0,1fr);gap:0 1.5ch;margin:1px 0;font:11px/1.45 ui-monospace,Menlo,Consolas,"Liberation Mono",monospace;text-align:left;hyphens:none}
#from i{font-style:normal;text-align:right;color:#1757ac}
#from code{grid-column:2;color:var(--grey);font:inherit;overflow-wrap:anywhere}
@media screen and (min-width:761px){html{background:#ececed}body{background:none}main{max-width:210mm;margin:24px auto 48px;padding:16mm 15mm 18mm;background:#fff;box-shadow:0 1px 3px rgba(0,0,0,.1)}
.si{margin-top:18mm;padding-top:12mm;border-top:.75pt solid var(--hair)}}
@media screen{a[data-k]{cursor:pointer;border-bottom:1px dotted #8ab4e6}tspan[data-k]{cursor:pointer}a[data-k]:hover,tspan[data-k]:hover{color:#1757ac;fill:#1757ac}
ol a:hover{text-decoration:underline}}
@media screen and (max-width:760px){main{margin:16px;max-width:none}.cols,.xyz{column-count:1}.tab{overflow-x:auto}}
@media print{#from{display:none}main{padding-right:1px}} /* Chrome lays a page of 680.3 px out with 681 and cuts off the rest */
/* a heading takes the next lines along: Safari and Firefox do not know "break-after: avoid" */
@supports (-webkit-nbsp-mode:space) or (-moz-appearance:none){h2,h3,.cap{break-inside:avoid}h2:after,h3:after{content:"";display:block;height:32pt;margin-bottom:-32pt}
@media print{.cap:after{content:"";display:block;height:32pt;margin-bottom:-32pt}}}
/* Safari prints no columns, and cuts through the lines of what is in some. It tears the rows of tables: there a number reaches over its source */
@supports (-webkit-nbsp-mode:space){@media print{.cols,.xyz{column-count:auto}.xyz:after{content:"";display:block;clear:both}
.xyz pre{float:left;width:calc((100% - 10mm)/3);margin-right:5mm}.xyz pre:nth-child(3n){margin-right:0}.xyz pre:nth-child(3n+1){clear:left}
.si tr:has(small) td:before{content:"";display:inline-block;width:1px;height:2.25em;margin:0 -1px -1.25em 0;vertical-align:text-top}}}
@page{size:A4;margin:16mm 15mm 17mm;@bottom-center{content:counter(page);font:8pt Arial,Helvetica,sans-serif;color:#666}}
'''

SCRIPT = '''
(function(){var data=JSON.parse(document.getElementById('sources').textContent),box=document.getElementById('from');
function line(tag,text){var e=document.createElement(tag);e.textContent=text;return e}
function open(el){var d=data[el.dataset.k],r=el.getBoundingClientRect();box.textContent='';
box.appendChild(line('b',d.value+(d.how?'  =  '+d.how:'')));
var file='';d.from.forEach(function(f){if(f[0]!==file)box.appendChild(line('div',file=f[0]));var e=line('p','');if(f[1])e.appendChild(line('i',f[1]));e.appendChild(line('code',f[2]));box.appendChild(e)});
box.hidden=false;box.style.left=box.style.top=0;var page=document.documentElement,at=box.getBoundingClientRect(),k=parseFloat(getComputedStyle(document.body).transform.slice(7))||1; // the window shows the paper at some scale
box.style.left=(Math.max(8,Math.min(r.left,page.clientWidth-at.width-12))-at.left)/k+'px';box.style.top=((r.bottom+at.height+12<page.clientHeight?r.bottom+7:Math.max(8,r.top-at.height-7))-at.top)/k+'px'}
var kept=null;
document.addEventListener('mouseover',function(e){var t=e.target.closest('[data-k]');if(t&&!kept)open(t);else if(!t&&!kept&&!box.contains(e.target))box.hidden=true});
document.documentElement.addEventListener('mouseleave',function(){if(!kept)box.hidden=true});
document.addEventListener('click',function(e){var t=e.target.closest('[data-k]');if(t){open(t);kept=t}else if(!box.contains(e.target)){kept=null;box.hidden=true}});
document.addEventListener('keydown',function(e){if(e.key==='Escape'){kept=null;box.hidden=true}})})()
'''


# an asterisk behind a letter or a number, as in 6-31G* and π*, is no mark
BOLD, ITALIC = (re.compile(r'(?:(?<=Δ)|(?<![\w*)]))%s(?=\S)([^*\n]+)(?<=\S)%s(?![\w*])' % (m, m)) for m in (r'\*\*', r'\*'))


def unmarked(s):
    """A text without its inline marks."""
    return re.sub(r'[_^~]\{([^}]*)\}', r'\1', ITALIC.sub(r'\1', BOLD.sub(r'\1', s)))


def rich(s):
    """Inline marks to HTML."""
    for mark, signs in (('_', LOW), ('^', HIGH)):
        back = {v: k for k, v in signs.items()}
        s = re.sub('[%s]+' % ''.join(back), lambda m: '%s{%s}' % (mark, ''.join(back[c] for c in m.group())), s)
    s = TAG.sub(r'<a data-k="\1">\2</a>', html.escape(s, False))
    s = re.sub(r'\^\{(\d+)([\d,–]*)\}', r'<sup><a href="#r\1">\1\2</a></sup>', s)
    s = re.sub(r'\^\{([^}]*)\}', r'<sup>\1</sup>', s)
    s = re.sub(r'_\{([^}]*)\}', r'<sub>\1</sub>', s)
    s = re.sub(r'~\{([^}]*)\}', lambda m: '<small>%s</small>' % re.sub(r'(:\d+)$', r'<wbr>\1', m[1]), s)           # a long name breaks before the number of the line
    # long names may break after a slash only
    s = re.sub(r'(?<![^\s(>])(?!https?:)[^\s<>/]+(?:/{1,2}[^\s<>/]+)+', lambda m: re.sub(r'([^/]+)', r'<nobr>\1</nobr>', m.group()).replace('/<', '/<wbr><'), s)
    return ITALIC.sub(r'<i>\1</i>', BOLD.sub(r'<b>\1</b>', s))


def whole_units(s):
    """No line ends within 'kcal/mol'."""
    return re.sub(r'<nobr>([^<]+)</nobr>/<wbr><nobr>([^<]+)</nobr>', lambda m: '<nobr>%s/%s</nobr>' % m.groups() if is_unit('/'.join(m.groups()).rstrip('.,;:)')) else m.group(), s) if '/<wbr>' in s else s


def prose(s):
    """The same for sentences. A number stays in one line with its unit and with its name: CV1 = 2.25 Å."""
    unit, out = lambda w: w in SOMETIMES or is_unit(w), []
    all_ = s.split(' ')
    bare_ = [re.sub('\x01\\d+\x03|\x02', '', w) for w in all_]
    for a, b, w in zip([''] + bare_, bare_, all_):
        joint = {a, b} & {'=', '±', '×'} or re.fullmatch(r'\(?[−+-]?\d[\d.,]*i?', a) and unit(b.rstrip('.,;:)')) or a in ('Figure', 'Figures', 'Table', 'Tables') and re.match(r'S?\d', b)
        out += ['\xa0' if joint else ' ', w]
    s = whole_units(rich(''.join(out[1:])))
    return re.sub(r'(?<![^\s>])[^\s<>()]*\([^\s<>()]{1,12}[–-][^\s<>()]{1,12}\)', r'<nobr>\g<0></nobr>', s)          # d(C–H)


def source_list(d):
    out = []
    for x in d.marks:
        found = [(place_of(y.src, d.p), y.src.line, y.src.text) for y in leaves(x)]
        out.append({'value': repr(float(x)).replace('-', '−') if x.src else show(x, 6), 'how': x.how if x.parts else '', 'from': list(dict.fromkeys(found))})
    return out


def place(x):
    """A coordinate; a space keeps the place of the minus sign."""
    return '% .6f' % (round(x, 6) + 0.)


def is_text(cells):
    return not all(re.fullmatch(r'[<−+\d.i]*( × 10(\^\{−?\d+\}|[⁻⁰¹²³⁴-⁹]+))?( ± [\d.]+)?(~\{.*\})?', plain(c)) for c in cells)


def table_html(b):
    _, number, caption, head, rows, note, wide = b
    left, long = [' class="l"' * is_text([r[k] for r in rows]) for k in range(len(head))], len(rows) > LONG
    widths = ' style="--w:%s"' % ' '.join('%.0ffr' % (8 + max(text_width(x, 7.5) for x in head[k].split() + [r[k] for r in rows] + [' '])) for k in range(len(head))) if long else ''
    out = ['<div class="tab%s%s"><p class="cap"><b>Table %s.</b> %s</p><table%s><thead><tr>' % (' wide' * wide, ' long' * long, number, prose(caption), widths)]
    out += ['<th%s>%s</th>' % (left[k], rich(h)) for k, h in enumerate(head)] + ['</tr></thead><tbody>']
    for r in rows:
        out.append('<tr>%s</tr>' % ''.join('<td%s>%s</td>' % (left[k], whole_units(rich(c))) for k, c in enumerate(r)))
    return ''.join(out) + '</tbody></table>%s</div>' % ('<p class="note">%s</p>' % prose(note) if note else '')


def render_html(d):
    out, title, columns, top, words = [], next(b[1] for b in d.blocks if b[0] == 'title'), False, 0, 0          # top, words: where the columns begin, and how much is in them
    for b in d.blocks:
        k = b[0]
        across = columns and (k == 'fig' and b[2].wide or k == 'tab' and b[6])
        if across:                                              # a pause of the columns: Safari draws twice what follows a "column-span"
            if words < 400:                                     # two or three lines are not worth two columns
                out[top] = out[top].replace('<div class="cols">', '<div class="cols one">')
            out.append('</div>')
        if k == 'title':
            out.append('<h1>%s</h1>' % prose(b[1]))
        elif k in ('authors', 'affiliation'):
            out.append('<p class="%s">%s</p>' % (k, rich(b[1])))
        elif k == 'abstract':
            out.append('<div class="abstract"><b>Abstract</b>%s</div><div class="cols">' % prose(b[1]))
            columns, top, words = True, len(out) - 1, 0
        elif k == 'si':
            out.append('</div><section class="si"><h1>%s</h1>' % prose(b[1]))
            columns = False
        elif k in ('h1', 'h2'):
            out.append('<h%d>%s</h%d>' % (int(k[1]) + 1, prose(b[1]), int(k[1]) + 1))
        elif k == 'p':
            out.append('<p>%s</p>' % prose(b[1]))
        elif k == 'li':
            out.append('<ul>%s</ul>' % ''.join('<li>%s</li>' % prose(x) for x in b[1]))
        elif k == 'fig':
            out.append('<figure%s>%s<figcaption><b>Figure %s.</b> %s</figcaption></figure>' % (' class="wide"' * b[2].wide, b[2].svg, b[1], prose(b[3])))
        elif k == 'tab':
            out.append('<div class="cols">%s</div>' % table_html(b) if not columns and not b[6] and len(b[4]) > LONG and len(b[3]) < 5 else table_html(b))
        elif k == 'refs':
            out.append('<ol>%s</ol>' % ''.join('<li id="r%d">%s</li>' % (n, re.sub(r'(https://doi\.org/\S+)', r'<a href="\1" target="_blank" rel="noopener">\1</a>', rich(x))) for n, x in enumerate(b[1], 1)))
        elif k == 'xyz':
            out.append('<div class="xyz">')
            for name, _, atoms in b[1]:                         # the name stays with the first atoms, the gap with the last one: Safari takes a margin to the next column
                lines = ['\t'.join([a[0]] + [place(x) for x in a[1:]]) + '\n' for a in atoms]
                out[-1] += '<pre><span><b>%s</b>%s</span>%s%s</pre>' % (html.escape(name), ''.join(lines[:3]), ''.join(lines[3:-1]), ''.join('<span>%s</span>' % x for x in lines[3:][-1:]))
            out[-1] += '</div>'
        words += len(plain(b[1])) if k in ('p', 'h1', 'h2') else 400 * (k != 'abstract')
        if across:
            out.append('<div class="cols">')
            top, words = len(out) - 1, 0
    out.append('</div>' if columns else '</section>')
    sources = json.dumps(source_list(d), ensure_ascii=False).replace('</', '<\\/')
    return ('<!DOCTYPE html>\n<html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">'
            '<meta name="generator" content="QM2Paper %s"><title>%s</title><style>%s</style></head><body><main>%s</main><div id="from" hidden></div>'
            '<script type="application/json" id="sources">%s</script><script>%s</script></body></html>\n' % (
                __version__, html.escape(unmarked(plain(title))), STYLE, '\n'.join(out).replace('<div class="cols">\n</div>', ''), sources, SCRIPT))


# ---------------------------------------------------------------- files out

FORMATS = ('pdf', 'docx', 'html', 'json', 'csv', 'xyz', 'svg', 'png')
FILE_OF = {'pdf': 'paper.pdf', 'docx': 'paper.docx', 'html': 'paper.html', 'json': 'paper.json', 'csv': 'numbers.csv', 'xyz': 'structures.xyz'}
DPI = 600                                                       # of PNG figures


def run(source, **options):
    """Read an input and write the paper.

    source is a folder, a JSON file or a dict; options are the same keys as in the JSON file.
    Returns the project: .sets with the states and their energies, .left with the files not used, .outputs with the paths written.
    """
    p = load(source, **options)
    p.outputs = write(p, compose(p))
    return p


def the_table(p):
    """The name of the one table that a paper is made of, or ''."""
    return END.sub('', os.path.basename(p.files[0])) if len(p.files) == 1 and not p.used else ''


def output_folder(p):
    if p.spec.get('output'):
        return os.path.abspath(os.path.join(p.base, p.spec['output']))
    if not isinstance(p.source, dict) and p.text and is_own_output(p.base):
        return p.base                                           # an edited paper.json goes back to where it came from
    stem = os.path.splitext(os.path.basename(p.source))[0] if p.text else ''
    alone = '' if 'folder' in p.spec else the_table(p)
    name = stem if stem not in ('', 'input', 'paper') else alone or os.path.basename(p.root) if p.files else ''
    return os.path.abspath(name + '_paper' if name else 'paper')


def digest(data):
    return hashlib.sha256(data).hexdigest()[:8]


def as_written(folder):
    """The check sums of files that qm2paper wrote into a folder, from the JSON files written with them."""
    out = set()
    for x in os.listdir(folder) if os.path.isdir(folder) else ():
        if re.fullmatch(r'paper(-\d+)?\.json', x):
            try:
                with open(os.path.join(folder, x), encoding='utf-8-sig') as f:
                    out.update(json.load(f)[SUMS].split())
            except (ValueError, KeyError, TypeError, AttributeError, OSError):
                pass
    return out


SUMS = '// files as written'                                    # in paper.json, to see later which files somebody has worked on
ORDER = '//order as found'                                      # in the input of the window, until somebody moves a state
TITLE, NAME = '//title as found', '//name as found'             # there too: the title of a paper and the name of a figure go with the contents until somebody writes another


def write(p, d, folder='', formats=(), pictures=(), place=''):
    """Write the files asked for; returns {format: path}. pictures are the figures as PNG, if somebody has drawn them already."""
    formats, folder, out, p.made = formats or p.spec.get('formats') or FORMATS, folder or output_folder(p), {}, []
    if os.path.isdir(folder) and not is_own_output(folder):
        there = sorted({FILE_OF.get(f, 'figures') for f in formats} & set(os.listdir(folder)))
        if there:
            raise InputError('%s holds %s, which qm2paper did not write. Choose another folder with "output" or -o.' % (folder, listed(there)))
    os.makedirs(folder, exist_ok=True)
    figures, place, known, sums = os.path.join(folder, 'figures'), place or relative_path(p.root, folder), as_written(folder), set()

    def edited(path):
        with open(path, 'rb') as f:
            data = f.read()
        if not path.endswith('.json'):
            return digest(data) not in known
        return not (p.text and os.path.samefile(path, p.source)) and json_edited(data)

    def put(kind, data, name=''):
        """Write a file, without touching what somebody has worked on since."""
        path = os.path.join(figures, name) if name else os.path.join(folder, FILE_OF[kind])
        data, (stem, end), first, why = data if isinstance(data, bytes) else data.encode(), os.path.splitext(path), os.path.basename(path), ''
        for n in itertools.count(2):
            there = os.path.exists(path)
            if there and edited(path):
                why = why or 'was edited after it was written, so it was kept'
            else:
                try:
                    with open(path, 'wb') as f:
                        f.write(data)
                    break
                except PermissionError:                         # Word and Excel lock the files they have open
                    if not there:
                        raise
                    why = why or 'is open in another program or write-protected'
            path = '%s-%d%s' % (stem, n, end)
        if why:
            p.notes.append('%s %s. The new one is %s.' % (first, why, os.path.basename(path)))
        out[kind] = figures if name else path
        p.made.append(path)
        sums.add(digest(data))

    put('json', as_input(p, place))
    figs, page = ['Figure_%s%d' % (a, n) for _, a, n in d.figures], d.html()
    if 'html' in formats:
        put('html', page)
    if 'csv' in formats:
        table = io.StringIO(newline='')
        csv.writer(table).writerows(numbers(p))
        put('csv', table.getvalue().encode('utf-8-sig'))
    if 'xyz' in formats and any(s.atoms for g in p.sets for s in g.basic()):
        put('xyz', xyz(p))
    if {'png', 'docx'} & set(formats) and figs and browser() and not pictures:
        try:
            pictures = pngs([f.svg for f, *_ in d.figures])
        except BrowserError as e:
            p.notes.append('No PNG figures: %s' % e)
    if {'svg', 'png'} & set(formats) and figs:
        for x in os.listdir(figures) if os.path.isdir(figures) else ():
            if re.fullmatch(r'Figure_S?\d+(-\d+)?\.(svg|png)', x) and not edited(os.path.join(figures, x)):
                os.remove(os.path.join(figures, x))
        os.makedirs(figures, exist_ok=True)
        for kind, files in (('svg', [clean(f.svg) for f, *_ in d.figures]), ('png', pictures)):
            for name, data in zip(figs, files) if kind in formats else ():
                put(kind, data, name + '.' + kind)
    if 'docx' in formats:
        put('docx', docx(d, pictures))
    if 'pdf' in formats:
        try:
            put('pdf', pdf(page))
        except BrowserError as e:
            p.notes.append('No PDF: %s Open paper.html in a browser and print it to a PDF.' % e)
    if len(p.made) > 1:
        rest = [os.path.join(a, x) for a in (folder, figures) if os.path.isdir(a) for x in os.listdir(a)]
        for path in rest if known else ():                      # what an earlier run wrote and nobody has touched
            if path not in p.made and os.path.isfile(path) and not path.endswith('.json') and not edited(path):
                with open(path, 'rb') as f:
                    sums.add(digest(f.read()))
        with open(out['json'], 'w', encoding='utf-8', newline='') as f:
            f.write(as_input(p, place, ' '.join(sorted(sums))))
    return out


def check_sum(spec):
    text = json.dumps({k: v for k, v in spec.items() if k != 'made by'}, sort_keys=True)
    return hashlib.sha256(text.encode()).hexdigest()[:12]


def json_edited(data):
    try:
        spec = json.loads(data.decode('utf-8-sig'))
        return spec['made by'].split()[-1] != check_sum(spec)
    except (ValueError, KeyError, AttributeError):
        return True


LOW, HIGH = dict(zip('0123456789', '₀₁₂₃₄₅₆₇₈₉')), dict(zip('0123456789+−', '⁰¹²³⁴⁵⁶⁷⁸⁹⁺⁻'))
DOWN = {ord(v): k.replace('−', '-') for k, v in HIGH.items()}


def small(s):
    """C_{4}H_{10} -> C₄H₁₀"""
    return re.sub(r'([_^])\{([\d+−]+)\}', lambda m: ''.join((LOW if m.group(1) == '_' else HIGH)[c] for c in m.group(2)), s)


def relative_path(path, start):
    try:
        path = os.path.relpath(path, start)
    except ValueError:                                          # another drive on Windows
        pass
    return path.replace(os.sep, '/')


def remarks(d):
    """The notes in an input: keys that begin with //."""
    return {k: v for k, v in d.items() if k.startswith('//') and k not in (SUMS, ORDER, NAME)}


def as_input(p, place, sums='', whole=False):
    """The input that gives this paper again, with every name written out so that it can be changed. place is the text for "folder", sums for the last line.

    whole: with the states that lack the energy or the level that is shown. The window offers others, which they may have.
    """
    spec, body = p.spec, remarks(p.spec)
    for k in ['title', 'authors', 'affiliation'] + TEXTS:
        body[k] = spec.get(k) or (small(auto_title(p)) if k == 'title' else '')
    if whole and not spec.get('title'):
        body[TITLE] = body['title']
    if p.files:
        body['folder'] = place
    if p.sets or p.left or whole or not p.tables:
        body['sets'] = []
    for g in p.sets:
        x = dict(g.remarks, name=g.name, type=g.type, energy=g.energy, unit=g.unit)
        units = {v.unit for s in g.states for y in s.parts + [s] for k, v in y.numbers.items() if k not in y.rows}
        if units or g.numbers_in:
            x['numbers_in'] = min(units, key=lambda u: (u == 'hartree', u)) if units else g.numbers_in
        if g.T is not None and (g.energy in ('G', 'H') or g.type == 'conformers' or len(g.temperatures) > 1):
            x['temperature'] = g.T
        if g.asked:
            x['reference'] = g.reference
        if g.wanted or (not g.steady if whole else g.settled):
            x['level'] = g.wanted or g.level
        if whole and (g.found or not g.fixed):
            x[ORDER] = True
        if g.quasi_harmonic:
            x['quasi_harmonic'] = True
        if g.standard_state != '1 atm':
            x['standard_state'] = g.standard_state
        x['states'], done = [], set()
        for s in [y for s in (g.whole if whole else g.states) for y in s.parts + [s]]:
            if s.label in done:
                continue
            done.add(s.label)
            y = dict(s.remarks, label=s.label)
            if s.parts:
                y['sum'] = [z.label for z in s.parts]
            elif s.jobs or s.rows:
                y['files'] = [relative_path(f, p.root) for f in list(dict.fromkeys(s.rows.values())) + list(dict.fromkeys(j.place for j in s.jobs) if g.settled and not whole else s.files)]
            y.update({k: float(v) if v.unit == x['numbers_in'] else '%s %s' % (plain_number(v), v.unit) for k, v in s.numbers.items() if k not in s.rows})
            if s.weight != 1:
                y['degeneracy'] = s.weight
            if s.is_ts is not None:
                y['ts'] = s.is_ts
            x['states'].append(y)
        body['sets'].append(x)
    if p.tables:
        body['tables'] = [table_input(t, p.root, whole) for t in p.tables]
    if spec.get('exclude'):
        body['exclude'] = spec['exclude']
    if spec.get('formats'):
        body['formats'] = spec['formats']
    if p.left:
        body['left_out'] = {relative_path(l.file, p.root): l.why for l in p.left}
    if sums:
        body[SUMS] = sums
    text = json.dumps(dict({'made by': 'qm2paper %s %s' % (__version__, check_sum(body))}, **body), indent=2, ensure_ascii=False)
    # short lists on one line, and all of numbers
    text = re.sub(r'\[\s+((?:-?[\d.]+(?:[eE][-+]?\d+)?|null)(?:,\s+(?:-?[\d.]+(?:[eE][-+]?\d+)?|null))*)\s+\]', lambda m: '[%s]' % ' '.join(m.group(1).split()), text)
    return re.sub(r'\[\s+((?:"[^"\n]*"|[-\d.]+)(?:,\s+(?:"[^"\n]*"|[-\d.]+)){0,5})\s+\]', lambda m: '[%s]' % re.sub(r'\s*\n\s*', ' ', m.group(1)), text) + '\n'


def numbers(p):
    """Rows for a spreadsheet: every number with the line it was read from, or how it was worked out."""
    yield ['set', 'state', 'quantity', 'value', 'unit', 'file', 'line', 'text', 'worked out as']

    def row(g, s, name, x, unit, digits=6):
        src = x.src
        quoted = src.text if src else ''
        return [g.name, s.label, name, repr(float(x)) if src else '%.*f' % (digits, x), unit, place_of(src, p) if src else '', src.line or '' if src else '',
                ' ' + quoted if quoted[:1] in ('=', '+', '-', '@') else quoted, '' if src else x.how]

    def cell(t, label, name, x, unit):
        return row(namedtuple('T', 'name')(t.name), namedtuple('S', 'label')(label), name, x, unit)

    for t in p.tables:
        lead, what = lambda y: y.name + ', ' if len(t.ys) > 1 else '', lambda y: t.axis if t.axis and len(t.ys) > 1 else y.name
        for y in t.ys if t.over else ():
            names_ = dict(zip((k for k, *_ in y.basins), 'ABCDE'))
            spots = [x for k, way, to in y.basins for x in [('minimum ' + names_[k], k)] + ([] if way is None else [('pass from %s to %s' % (names_[k], names_[to]), way)])]
            for name, k in spots or [(name, best(y.rows, key=lambda k: y.values[k])) for name, best in (('highest', max), ('lowest', min))]:
                yield cell(t, '%s%s at %s' % (lead(y), name, at_x(y, k)), what(y), y.num(k), y.unit)
        for y in t.ys if t.kind in ('bars', 'none') else ():
            for k in y.rows:
                yield cell(t, y.x.cells[k], y.name, y.num(k), y.unit)
        for y, turns in zip(t.ys, t.turns):
            for x in turns:
                yield cell(t, '%s%s at %s' % (lead(y), x.word.lower(), at_x(y, x.row)), what(y), y.num(x.row), y.unit)
        for y in t.ys if t.kind == 'line' and not t.turns else ():
            for name, x in zip(('mean', 'standard deviation', 'lowest', 'highest'), spread(y) if y.rows else ()):
                yield cell(t, lead(y) + name, what(y), x, y.unit)
        for y in t.ys if t.kind == 'points' else ():
            r, mean, _ = agreement(y) if y.rows else (None, None, 0)
            for name, x, unit in (('correlation coefficient', r, ''), ('mean absolute difference', mean, y.unit)):
                if x is not None:
                    yield cell(t, name, '%s against %s' % (y.name, y.x.name), x, unit)
    total = {'E': 'E', 'E0': 'E + ZPE', 'H': 'H', 'G': 'G'}
    for g in p.sets:
        for s in g.basic():
            for name, x, _ in terms(g, s):
                yield row(g, s, name.replace('*', ''), x, 'hartree')
            if s.freqs:
                yield row(g, s, 'lowest mode', min(s.freqs), 'cm-1')
        for s in g.states:
            if s.numbers:
                for k, x in s.numbers.items():
                    yield row(g, s, k, x, x.unit)
            elif not s.value.src:
                yield row(g, s, total[g.energy], s.value, 'hartree')
            if s.dE is not None:
                for a in columns(g):
                    yield row(g, s, SYMBOL[a], relative(g, s, a), g.unit)
            if s.share is not None:
                yield row(g, s, 'population', Num(100 * s.share, None, s.share.how, (s.share,)), '%', 3)


def xyz(p):
    out = []
    for g in p.sets:
        for s in g.basic():
            if s.atoms:
                out += [str(len(s.atoms)), '%s%s  %s = %.6f hartree' % (g.name + ', ' if g.name else '', s.label, {'E0': 'E+ZPE'}.get(g.energy, g.energy), s.value)]
                out += ['%-2s %14s %14s %14s' % (a[0], place(a[1]), place(a[2]), place(a[3])) for a in s.atoms]
    return '\n'.join(out) + '\n'


def clean(picture):
    """An SVG on its own, without the links to the sources."""
    return re.sub(r'<tspan data-k="\d+">([^<]*)</tspan>', r'\1', picture)


# ---------------------------------------------------------------- a browser without a window: PDF and PNG

class BrowserError(Exception):
    """No browser, or it failed."""


@functools.lru_cache(None)
def browser():
    """Path of a Chrome, Chromium or Edge, or ''."""
    if 'QM2PAPER_BROWSER' in os.environ:
        return os.environ['QM2PAPER_BROWSER']
    for name in ('google-chrome', 'google-chrome-stable', 'chromium', 'chromium-browser', 'chrome', 'microsoft-edge', 'microsoft-edge-stable', 'msedge',
                 'brave-browser', 'chrome-headless-shell'):
        if shutil.which(name):
            return shutil.which(name)
    places = ['/Applications/%s.app/Contents/MacOS/%s' % (x, x) for x in ('Google Chrome', 'Microsoft Edge', 'Chromium', 'Brave Browser')]
    for base in ('PROGRAMFILES', 'PROGRAMFILES(X86)', 'LOCALAPPDATA'):
        places += [os.path.join(os.environ.get(base, '-'), *x) for x in (('Google', 'Chrome', 'Application', 'chrome.exe'), ('Microsoft', 'Edge', 'Application', 'msedge.exe'))]
    home = os.path.expanduser('~')
    for x in ('.cache/puppeteer/chrome-headless-shell/*/*/chrome-headless-shell*', '.cache/puppeteer/chrome/*/*/chrome', '.cache/ms-playwright/chromium*/*/chrome',
              '.cache/ms-playwright/chromium*/*/headless_shell', 'Library/Caches/ms-playwright/chromium*/*/*.app/Contents/MacOS/*'):
        places += sorted(glob.glob(os.path.join(home, x)), reverse=True)
    return next((x for x in places if os.path.isfile(x) and os.access(x, os.X_OK)), '')


@contextlib.contextmanager
def scratch(folder=None):
    """A temporary folder. What cannot be deleted at the end, such as a file that the browser still holds, is left to the system."""
    path = tempfile.mkdtemp(prefix='qm2paper-', dir=folder)
    try:
        yield path
    finally:
        shutil.rmtree(path, ignore_errors=True)


def browse(page, *flags, timeout=180):
    """Open a page we wrote ourselves in a browser without a window."""
    if not browser():
        raise BrowserError('Chrome, Chromium or Edge was not found.')
    with scratch() as tmp:
        source, result = os.path.join(tmp, 'page.html'), os.path.join(tmp, 'result')
        with open(source, 'w', encoding='utf-8') as f:
            f.write(page)
        command = [browser(), '--headless', '--no-sandbox', '--disable-gpu', '--disable-dev-shm-usage', '--no-first-run', '--no-default-browser-check',
                   '--disable-extensions', '--user-data-dir=' + os.path.join(tmp, 'profile')] + [x.replace('RESULT', result) for x in flags]
        try:
            done = subprocess.run(command + [pathlib.Path(source).as_uri()], stdin=subprocess.DEVNULL, stdout=subprocess.PIPE, stderr=subprocess.PIPE, timeout=timeout)
        except (OSError, subprocess.TimeoutExpired) as e:
            raise BrowserError('%s did not run (%s).' % (os.path.basename(browser()), type(e).__name__))
        if os.path.isfile(result):
            with open(result, 'rb') as f:
                return f.read()
        if done.returncode or not done.stdout:
            said = done.stderr.decode('utf-8', 'replace').strip()
            missing = re.search(r'loading shared libraries: ([^\s:]+)', said)
            if missing:
                raise BrowserError('%s does not start on this computer, %s is missing.' % (os.path.basename(browser()), missing.group(1)))
            raise BrowserError('%s failed: %s' % (os.path.basename(browser()), said.split('\n')[-1][:200]))
        return done.stdout


def pdf(page):
    data = browse(page, '--no-pdf-header-footer', '--print-to-pdf-no-header', '--print-to-pdf=RESULT')
    if data[:5] != b'%PDF-':
        raise BrowserError('%s gave no PDF.' % os.path.basename(browser()))
    return data


# Drawn by the browser: an SVG as a PNG of the given resolution.
TO_PNG = '''async function toPng(svg,dpi){try{const im=new Image();im.src='data:image/svg+xml;charset=utf-8,'+encodeURIComponent(svg);await im.decode();
const v=svg.match(/viewBox="0 0 ([\\d.]+) ([\\d.]+)"/),c=document.createElement('canvas');c.width=Math.round(v[1]*dpi/72);c.height=Math.round(v[2]*dpi/72);
const g=c.getContext('2d',{willReadFrequently:true}); // Safari without graphics gives nothing back otherwise
g.fillStyle='#37c';g.fillRect(0,0,1,1);const p=g.getImageData(0,0,1,1).data;if(Math.hypot(p[0]-51,p[1]-119,p[2]-204)>30)return ''; // some browsers hide what was drawn
g.fillStyle='#fff';g.fillRect(0,0,c.width,c.height);g.drawImage(im,0,0,c.width,c.height);return c.toDataURL('image/png').split(',')[1]||''}catch(e){return ''}}'''


def pngs(pictures):
    page = ('<!DOCTYPE html><meta charset="utf-8"><body><script type="application/json" id="in">%s</script><script>%s;(async()=>{const out=[];'
            'for(const s of JSON.parse(document.getElementById("in").textContent))out.push(await toPng(s,%d));document.body.textContent="PNG:"+out.join(" ")+":END"})()</script>') % (
                json.dumps([clean(x) for x in pictures]).replace('</', '<\\/'), TO_PNG, DPI)
    m = re.search(rb'PNG:([\w+/= ]*):END', browse(page, '--virtual-time-budget=60000', '--dump-dom'))
    drawn = [sized(base64.b64decode(x)) for x in m.group(1).split()] if m else []
    if len(drawn) < len(pictures):
        raise BrowserError('%s drew nothing.' % os.path.basename(browser()))
    return drawn


def sized(png, dpi=DPI):
    """Note the resolution in the file, so that it comes out at the right size."""
    body = b'pHYs' + struct.pack('>IIB', round(dpi / .0254), round(dpi / .0254), 1)
    return png[:33] + struct.pack('>I', 9) + body + struct.pack('>I', zlib.crc32(body)) + png[33:] if b'pHYs' not in png[:200] else png


# ---------------------------------------------------------------- Word

SPACES = ' '.join('xmlns:%s="http://schemas.openxmlformats.org/%s"' % x for x in (
    ('w', 'wordprocessingml/2006/main'), ('r', 'officeDocument/2006/relationships'), ('wp', 'drawingml/2006/wordprocessingDrawing'), ('a', 'drawingml/2006/main'),
    ('pic', 'drawingml/2006/picture')))
XML = '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>\n'
REL = 'http://schemas.openxmlformats.org/officeDocument/2006/relationships/'
SANS = '<w:rFonts w:ascii="Arial" w:hAnsi="Arial" w:cs="Arial" w:eastAsia="Malgun Gothic"/>'
TEXT_WIDTH = 482                                                # A4 with margins of 2 cm, in points
BLANK = ('iVBORw0KGgoAAAANSUhEUgAAAAEAAAABCAYAAAAfFcSJAAAADUlEQVR42mP8/5+hHgAHggJ/PchI7wAAAABJRU5ErkJggg==')


class Runs(HTMLParser):
    """The HTML that rich() makes, as runs of a Word paragraph."""

    def __init__(self, links=None, look=''):
        super().__init__()
        self.out, self.on, self.links, self.look, self.link = [], [], links, look, ''

    def handle_starttag(self, tag, attrs):
        if tag == 'small':
            self.out.append('<w:r><w:br/></w:r>')
        if tag == 'a' and self.links is not None and dict(attrs).get('href', '').startswith('http'):
            self.link = self.links(dict(attrs)['href'])
            self.out.append('<w:hyperlink r:id="%s">' % self.link)
        if tag not in ('wbr', 'br'):
            self.on.append(tag)

    def handle_endtag(self, tag):
        if tag in self.on:
            self.on.remove(tag)
        if tag == 'a' and self.link:
            self.out.append('</w:hyperlink>')
            self.link = ''

    def handle_data(self, s):
        look = ''.join(x for tag, x in (('b', '<w:b/>'), ('i', '<w:i/>'), ('small', '<w:color w:val="808080"/><w:sz w:val="11"/>'),
                                        ('sup', '<w:vertAlign w:val="superscript"/>'), ('sub', '<w:vertAlign w:val="subscript"/>')) if tag in self.on)
        self.out.append('<w:r>%s<w:t xml:space="preserve">%s</w:t></w:r>' % ('<w:rPr>%s</w:rPr>' % (self.look + look) if self.look or look else '', html.escape(s, False)))


def docx(d, pictures=()):
    """The same paper as an editable manuscript in one column."""
    rels, media, body = [], {}, []

    def rel(kind, target, outside=False):
        rels.append('<Relationship Id="rId%d" Type="%s%s" Target="%s"%s/>' % (len(rels) + 1, REL, kind, html.escape(target), ' TargetMode="External"' if outside else ''))
        return 'rId%d' % len(rels)

    for kind in ('styles', 'numbering', 'settings', 'footer'):
        rel(kind, kind + '.xml')
    footer = 'rId4'

    def text(s, look=''):
        r = Runs(lambda url: rel('hyperlink', url, True), look)
        r.feed(re.sub(r'(https://doi\.org/[^\s<]+)', r'<a href="\1">\1</a>', rich(plain(s))) if 'https://doi.org/' in s else prose(plain(s)))
        r.close()
        return ''.join(r.out)

    def para(style, inner, more=''):
        body.append('<w:p><w:pPr><w:pStyle w:val="%s"/>%s</w:pPr>%s</w:p>' % (style, more, inner))

    def section(columns=1, kind='nextPage'):
        return ('<w:sectPr><w:footerReference w:type="default" r:id="%s"/><w:type w:val="%s"/><w:pgSz w:w="11906" w:h="16838"/>'
                '<w:pgMar w:top="1134" w:right="1134" w:bottom="1134" w:left="1134" w:header="567" w:footer="567" w:gutter="0"/><w:cols w:num="%d" w:space="284"/></w:sectPr>' % (
                    footer, kind, columns))

    def picture(n, number, f, caption):
        w, h = (float(x) for x in re.search(r'viewBox="0 0 ([\d.]+) ([\d.]+)"', f.svg).groups())
        k = min(1., TEXT_WIDTH / w)
        size = 'cx="%d" cy="%d"' % (w * k * 12700, h * k * 12700)
        name = 'figure_' + number
        media['media/%s.png' % name] = pictures[n] if n < len(pictures) else base64.b64decode(BLANK)
        media['media/%s.svg' % name] = clean(f.svg).encode()
        a, b = rel('image', 'media/%s.png' % name), rel('image', 'media/%s.svg' % name)
        para('Figure', '<w:r><w:drawing><wp:inline distT="0" distB="0" distL="0" distR="0"><wp:extent %s/><wp:docPr id="%d" name="Figure %s" descr="%s"/><a:graphic>'
             '<a:graphicData uri="http://schemas.openxmlformats.org/drawingml/2006/picture"><pic:pic><pic:nvPicPr><pic:cNvPr id="%d" name="%s"/><pic:cNvPicPr/></pic:nvPicPr>'
             '<pic:blipFill><a:blip r:embed="%s"><a:extLst><a:ext uri="{96DAC541-7B7A-43D3-8B79-37D633B846F1}"><asvg:svgBlip '
             'xmlns:asvg="http://schemas.microsoft.com/office/drawing/2016/SVG/main" r:embed="%s"/></a:ext></a:extLst></a:blip><a:stretch><a:fillRect/></a:stretch></pic:blipFill>'
             '<pic:spPr><a:xfrm><a:off x="0" y="0"/><a:ext %s/></a:xfrm><a:prstGeom prst="rect"><a:avLst/></a:prstGeom></pic:spPr></pic:pic></a:graphicData></a:graphic>'
             '</wp:inline></w:drawing></w:r>' % (size, n + 1, number, html.escape(re.sub(r'<[^>]+>', '', rich(plain(caption)))), n + 1, name, a, b, size))
        para('Caption', text('**Figure %s.** %s' % (number, caption)))

    def table(number, caption, head, rows, note, wide):
        para('Caption', text('**Table %s.** %s' % (number, caption)), '<w:keepNext/><w:spacing w:before="200" w:after="60"/>')
        left = [is_text([r[k] for r in rows]) for k in range(len(head))]
        room, least = [], []                                    # points each column asks for, 8 pt text over 5.5 pt text; and those without which a word breaks
        for k in range(len(head)):
            cells = [plain(x).partition('~{') for x in [head[k]] + [r[k] for r in rows]]
            cells = [(re.sub(r'[*{}^_]', '', a), b) for a, _, b in cells]
            word = 6 + 1.12 * max([text_width(w, 8) for a, _ in cells for w in a.split()] or [0.])                         # the head is bold
            room.append(max([14., word] + [6 + max(4.7 * len(a), min(3. * len(b), 96)) for a, b in cells]))
            least.append(min(word, 220.))
        width = int(20 * min(TEXT_WIDTH, max(sum(room), TEXT_WIDTH if wide or len(head) > 5 else 84 * len(head))))
        narrow = [min(x, 220.) for x in room]
        spare = width / 20 - sum(least)
        if 0 < spare < sum(narrow) - sum(least):                # the page is too narrow: long texts and the small names give way, no number does
            narrow = [a + (x - a) * spare / (sum(narrow) - sum(least)) for a, x in zip(least, narrow)]
        shares = [int(width * x / sum(narrow)) for x in narrow]
        body.append('<w:tbl><w:tblPr><w:tblW w:w="%d" w:type="dxa"/><w:tblBorders><w:top w:val="single" w:sz="8" w:space="0" w:color="191919"/>'
                    '<w:bottom w:val="single" w:sz="8" w:space="0" w:color="191919"/></w:tblBorders><w:tblLayout w:type="fixed"/>'
                    '<w:tblCellMar><w:left w:w="60" w:type="dxa"/><w:right w:w="60" w:type="dxa"/></w:tblCellMar></w:tblPr><w:tblGrid>%s</w:tblGrid>' % (
                        width, ''.join('<w:gridCol w:w="%d"/>' % x for x in shares)))
        for n, r in enumerate([head] + rows):
            body.append('<w:tr><w:trPr><w:cantSplit/>%s</w:trPr>' % ('' if n else '<w:tblHeader/>'))
            for k, c in enumerate(r):
                body.append('<w:tc><w:tcPr><w:tcW w:w="%d" w:type="dxa"/>%s<w:vAlign w:val="%s"/></w:tcPr><w:p><w:pPr><w:pStyle w:val="TableText"/>%s%s</w:pPr>%s</w:p></w:tc>' % (
                    shares[k], '' if n else '<w:tcBorders><w:bottom w:val="single" w:sz="4" w:space="0" w:color="191919"/></w:tcBorders>', 'top' if n else 'bottom',
                    '<w:keepNext/>' if n < min(4, len(rows)) else '', '' if left[k] else '<w:jc w:val="right"/>', text(c, '' if n else '<w:b/>')))
            body.append('</w:tr>')
        body.append('</w:tbl>')
        para('Note', text(note) if note else '')

    styles = {'title': 'Title', 'authors': 'Author', 'affiliation': 'Affiliation', 'h1': 'Heading1', 'h2': 'Heading2', 'p': 'Normal'}
    pictures, shown, last = list(pictures), 0, section()
    for b in d.blocks:
        k = b[0]
        if k in styles:
            para(styles[k], text(b[1]))
        elif k == 'abstract':
            para('Abstract', text('**Abstract** ' + b[1]))
        elif k == 'si':
            para('Title', text(b[1]), '<w:pageBreakBefore/>')
        elif k in ('li', 'refs'):
            for x in b[1]:
                para('ListItem' if k == 'li' else 'Reference', text(x))
        elif k == 'fig':
            picture(shown, *b[1:])
            shown += 1
        elif k == 'tab':
            table(*b[1:])
        elif k == 'xyz':
            body.append('<w:p><w:pPr><w:pStyle w:val="Coordinates"/>%s</w:pPr></w:p>' % section())
            for name, _, atoms in b[1]:
                para('Coordinates', '<w:r><w:rPr><w:b/></w:rPr><w:t>%s</w:t></w:r>' % html.escape(name) + ''.join(
                    '<w:r><w:br/><w:t>%s</w:t>%s</w:r>' % (a[0], ''.join('<w:tab/><w:t>%s</w:t>' % place(x).strip() for x in a[1:])) for a in atoms),
                     '<w:keepLines/>' if len(atoms) < 60 else '')
            last = section(3, 'continuous')

    def style(name, look='', para_look='', based='Normal', title=''):
        return '<w:style w:type="paragraph" w:styleId="%s"%s><w:name w:val="%s"/>%s%s<w:pPr>%s</w:pPr><w:rPr>%s</w:rPr></w:style>' % (
            name, ' w:default="1"' if name == 'Normal' else ' w:customStyle="1"' if not title else '', title or name, '<w:basedOn w:val="%s"/>' % based if name != 'Normal' else '',
            '<w:qFormat/>', para_look, look)

    def gaps(before, after, lines=''):
        return '<w:spacing w:before="%d" w:after="%d"%s/>' % (before, after, ' w:line="%d" w:lineRule="auto"' % lines if lines else '')

    parts = {
        '[Content_Types].xml': '<Types xmlns="http://schemas.openxmlformats.org/package/2006/content-types"><Default Extension="rels" '
        'ContentType="application/vnd.openxmlformats-package.relationships+xml"/><Default Extension="xml" ContentType="application/xml"/><Default Extension="png" ContentType="image/png"/>'
        '<Default Extension="svg" ContentType="image/svg+xml"/><Override PartName="/docProps/core.xml" ContentType="application/vnd.openxmlformats-package.core-properties+xml"/>'
        '<Override PartName="/word/document.xml" ContentType="application/vnd.openxmlformats-officedocument.wordprocessingml.document.main+xml"/>%s</Types>' % ''.join(
            '<Override PartName="/word/%s.xml" ContentType="application/vnd.openxmlformats-officedocument.wordprocessingml.%s+xml"/>' % (x, x) for x in ('styles', 'numbering', 'settings', 'footer')),
        '_rels/.rels': '<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships"><Relationship Id="rId1" Type="%sofficeDocument" Target="word/document.xml"/>'
        '<Relationship Id="rId2" Type="http://schemas.openxmlformats.org/package/2006/relationships/metadata/core-properties" Target="docProps/core.xml"/></Relationships>' % REL,
        'docProps/core.xml': '<cp:coreProperties xmlns:cp="http://schemas.openxmlformats.org/package/2006/metadata/core-properties" xmlns:dc="http://purl.org/dc/elements/1.1/">'
        '<dc:title>%s</dc:title><dc:creator>%s</dc:creator></cp:coreProperties>' % tuple(html.escape(re.sub(r'<[^>]+>', '', rich(plain(next((b[1] for b in d.blocks if b[0] == k), '')))), False)
                                                                                      for k in ('title', 'authors')),
        'word/document.xml': '<w:document %s><w:body>%s%s</w:body></w:document>' % (SPACES, ''.join(body), last),
        'word/_rels/document.xml.rels': '<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">%s</Relationships>' % ''.join(rels),
        'word/settings.xml': '<w:settings %s><w:defaultTabStop w:val="720"/><w:compat><w:compatSetting w:name="compatibilityMode" w:uri="http://schemas.microsoft.com/office/word" w:val="15"/>'
        '</w:compat></w:settings>' % SPACES,
        'word/footer.xml': '<w:ftr %s><w:p><w:pPr><w:pStyle w:val="Note"/><w:jc w:val="center"/></w:pPr><w:r><w:fldChar w:fldCharType="begin"/></w:r><w:r><w:instrText>PAGE</w:instrText></w:r>'
        '<w:r><w:fldChar w:fldCharType="end"/></w:r></w:p></w:ftr>' % SPACES,
        'word/numbering.xml': '<w:numbering %s>%s%s</w:numbering>' % (SPACES, ''.join(
            '<w:abstractNum w:abstractNumId="%d"><w:multiLevelType w:val="singleLevel"/><w:lvl w:ilvl="0"><w:start w:val="1"/><w:numFmt w:val="%s"/><w:lvlText w:val="%s"/><w:lvlJc w:val="left"/>'
            '<w:pPr><w:ind w:left="%d" w:hanging="%d"/></w:pPr></w:lvl></w:abstractNum>' % x for x in ((1, 'bullet', '•', 284, 227), (2, 'decimal', '%1.', 454, 454))), ''.join(
                '<w:num w:numId="%d"><w:abstractNumId w:val="%d"/></w:num>' % (n, n) for n in (1, 2))),
        'word/styles.xml': '<w:styles %s><w:docDefaults><w:rPrDefault><w:rPr><w:rFonts w:ascii="Times New Roman" w:hAnsi="Times New Roman" w:cs="Times New Roman" w:eastAsia="Batang"/>'
        '<w:sz w:val="22"/><w:lang w:val="en-US" w:eastAsia="ko-KR"/></w:rPr></w:rPrDefault></w:docDefaults>%s</w:styles>' % (SPACES, ''.join((
            style('Normal', '', '<w:widowControl/>' + gaps(0, 120, 300), title='Normal'),
            style('Title', SANS + '<w:b/><w:sz w:val="34"/>', gaps(0, 160, 252), title='Title'),
            style('Author', SANS + '<w:sz w:val="21"/>', gaps(0, 40, 252)),
            style('Affiliation', SANS + '<w:color w:val="666666"/><w:sz w:val="18"/>', gaps(0, 80, 252)),
            style('Abstract', '', '<w:pBdr><w:top w:val="single" w:sz="6" w:space="6" w:color="C2C2C2"/><w:bottom w:val="single" w:sz="6" w:space="6" w:color="C2C2C2"/></w:pBdr>' + gaps(200, 240, 276)),
            style('Heading1', SANS + '<w:b/><w:sz w:val="24"/>', '<w:keepNext/>' + gaps(280, 80, 252) + '<w:outlineLvl w:val="0"/>', title='heading 1'),
            style('Heading2', SANS + '<w:b/><w:sz w:val="20"/>', '<w:keepNext/>' + gaps(200, 60, 252) + '<w:outlineLvl w:val="1"/>', title='heading 2'),
            style('Figure', '', '<w:keepNext/>' + gaps(200, 80) + '<w:jc w:val="center"/>'),
            style('Caption', SANS + '<w:sz w:val="17"/>', gaps(0, 220, 252), title='caption'),
            style('TableText', SANS + '<w:sz w:val="16"/>', gaps(24, 24)),
            style('Note', SANS + '<w:color w:val="666666"/><w:sz w:val="15"/>', gaps(40, 160)),
            style('ListItem', '', '<w:numPr><w:numId w:val="1"/></w:numPr>' + gaps(0, 60, 276)),
            style('Reference', '<w:sz w:val="20"/>', '<w:keepLines/><w:numPr><w:numId w:val="2"/></w:numPr>' + gaps(0, 60, 252)),
            style('Coordinates', SANS + '<w:sz w:val="13"/>', '<w:tabs><w:tab w:val="decimal" w:pos="720"/><w:tab w:val="decimal" w:pos="1560"/><w:tab w:val="decimal" w:pos="2400"/></w:tabs>' + gaps(0, 140)))))}
    out = io.BytesIO()
    with zipfile.ZipFile(out, 'w', zipfile.ZIP_DEFLATED) as z:
        for name, s in parts.items():
            z.writestr(name, XML + s)
        for name, data in media.items():
            z.writestr('word/' + name, data)
    return out.getvalue()


# ---------------------------------------------------------------- the browser interface: a server for one person on this computer

LOOKS_LIKE_OUTPUT = re.compile(r'(?i)\.(log|out|output|txt|dat|csv|tsv|xvg|xls[xm])(\.gz)?$')


def look(path):
    """What is in a folder: subfolders with the number of outputs and tables in them, tables, and inputs written earlier."""
    given = path or '.'
    for path in (given, re.sub(r'''^\s*(["']?)(.*?)\1\s*$''', r'\2', given)):     # as it is, or without the quotes of a copied path
        path = os.path.abspath(os.path.expanduser(path))
        if os.path.isfile(path):
            path = os.path.dirname(path)
        if os.path.isdir(path):
            break
    else:
        raise InputError('Folder not found: %s' % path)
    end = time.monotonic() + .8                                 # slow disks: names first, numbers as far as they come

    def is_(kind, e):
        try:
            return getattr(e, 'is_' + kind)()
        except OSError:                                         # a link to itself, or to a disk that is gone
            return False

    def outputs(folder, deeper=True):
        n = 0
        try:
            with os.scandir(folder) as entries:
                for e in entries:
                    if LOOKS_LIKE_OUTPUT.search(e.name):
                        n += is_('file', e)
                    elif deeper and e.name[0] != '.' and is_('dir', e) and time.monotonic() < end:
                        n += outputs(e.path, False)
        except OSError:
            pass
        return n

    try:
        entries = sorted(os.scandir(path), key=lambda e: natural(e.name))
    except OSError as e:
        raise InputError('%s cannot be opened: %s' % (path, e.strerror))
    up = os.path.dirname(path)
    drives = [d for d in getattr(os, 'listdrives', list)() if d != path] if up == path else []     # Windows, Python 3.12 and newer
    return {'path': path, 'parent': up if up != path else '', 'outputs': outputs(path),
            'folders': [{'name': d, 'path': d, 'outputs': None} for d in drives] +
                       [{'name': e.name, 'path': e.path, 'outputs': outputs(e.path) if time.monotonic() < end else None}
                         for e in entries if e.name[0] != '.' and is_('dir', e)],
            **{k: [{'name': e.name, 'path': e.path} for e in entries if end_.search(e.name) and e.name[0] != '.' and is_('file', e)][:30]
               for k, end_ in (('inputs', re.compile(r'\.json$')), ('tables', TABLE))}}


BY_HAND, PLACE = 'left out by hand', '//place in the window'


def unused(g):
    """The states of a set that were left out in the window. They stay in its input, in their places and with a mark."""
    states = g.get('states') if isinstance(g, dict) else None
    return [x for x in states if isinstance(x, dict) and x.get('unused') is True] if isinstance(states, list) else []


def without_unused(spec):
    """An input of the window without the states and tables that were left out there."""
    sets, files = [], {}
    tables = [dict(t, **{PLACE: k}) for k, t in enumerate(spec.get('tables') or []) if t.get('unused') is not True]
    for k, g in enumerate(spec['sets']):
        out = unused(g)
        states = [x for x in g['states'] if x not in out]
        files.update({f: BY_HAND for x in out for f in x.get('files', ())})
        if states:
            sets.append(dict(g, states=states, **{PLACE: k}))
            if g.get('reference') in {x['label'] for x in out} - {x['label'] for x in states}:
                del sets[-1]['reference']
    if not sets and not tables:
        raise InputError('Everything was left out.')
    return dict(spec, sets=sets, left_out=dict(spec.get('left_out') or {}, **files), **{'tables': tables} if tables or 'tables' in spec else {})


def with_unused(spec, before, sets_at, tables_at):
    """The input that was worked out, with everything that was in it before. sets_at, tables_at: the places of its sets and tables there, or behind."""
    sets, tables = before['sets'][:], list(before.get('tables') or ())
    for k, g in zip(sets_at, spec['sets']):
        if k < len(sets):
            new = {x['label']: x for x in g['states']}
            g['states'] = [x if x in unused(sets[k]) else new[x['label']] for x in sets[k]['states']]
            g = g if 'reference' in g or 'reference' not in sets[k] else dict(g, reference=sets[k]['reference'])
        sets[k:k + 1] = [g]
    for k, t in zip(tables_at, spec.get('tables', ())):
        tables[k:k + 1] = [t]
    return dict(spec, sets=sets, **{'tables': tables} if tables else {})


def choices(g):
    """(energies, levels) that can be asked for. A state with outputs that lacks one is left out then, but a number that nobody typed in would be missing."""
    have = {a: [s for s in g.whole if getattr(s, a) is not None] for a in ENERGIES}
    energies = [a for a, x in have.items() if all(s in x for s in g.states) or len(x) > 1 and all(s in x or s.jobs or s.parts for s in g.whole)]
    r, part = g.recipe, {'G': 'dG', 'H': 'dH', 'E0': 'ZPE'}.get(g.energy, 'E')
    can = {id(x) for s in g.whole for x in s.parts or [s] if x.jobs and g.energy not in x.typed and getattr(x.core, part) is not None}
    return energies, sorted({level_text(j) for k, j in r.sample.items() if can & set(r.have[k])}) if r else []


def view(p):
    """A project as the interface shows it."""
    sets = []
    for g in p.sets:
        k, r, (energies, levels) = decimals(g) if g.states[0].dE is not None else 6, g.recipe, choices(g)
        sets.append({
            'name': g.name, 'type': g.type, 'energy': g.energy, 'unit': g.unit, 'reference': g.reference, 'level': g.level, 'temperature': g.T, 'temperatures': g.temperatures,
            'energies': energies, 'levels': levels, 'chosen': level_text(r.sample[r.energy]) if r else '',
            'frequencies': any(s.freqs for s in g.basic()), 'quasi_harmonic': g.quasi_harmonic, 'standard_state': g.standard_state, 'checks': g.checks,
            'states': [{'label': s.label, 'value': show(s.dE if s.dE is not None else s.value, k), 'share': '' if s.share is None else percent(s.share), 'parts': [x.label for x in s.parts],
                        'files': list(dict.fromkeys(place_of(Src(j.place, 0, ''), p) for x in s.parts or [s] for j in x.jobs))} for s in g.states]})
    tables = []
    for t in p.tables:
        first, many = t.parts[0][1], len(t.parts) > 1
        sheet, drawn, error = first.sheets[0], [y for y in t.ys if y.rows], {id(c): sheet_.called(e) for sheet_ in t.sheets for c, e in sheet_.errors[::-1]}
        shared = many and t.over or t.kind in ('line', 'points') and len(drawn) > 1 and len(panels_of(drawn)) == 1
        tables.append({
            'name': t.name, 'kind': t.kind, 'several': many, 'x': sheet.called(first.x), 'xname': t.x.title,
            'over': sheet.called(first.over) if t.over else '', 'overname': t.over.title if t.over else '', 'map': [sheet.called(c) for c in ((first.x, first.over) if t.over else sheet.grid)], 'axis': t.own_axis or t.axis or shared_words(drawn) if shared else None, 'checks': t.checks,
            'curves': [{'label': name if many else y.title, 'ref': sheet.called(y), 'error': error_column(y), 'files': [place_of(Src(x.sheets[0].place, 0, ''), p)]}
                       for name, x in t.parts for y in (x.ys[:1] if many else x.ys)],
            'columns': [{'ref': sheet.called(c), 'title': c.title, 'numbers': bool(c.values), 'error': error.get(id(c), '')} for c in sheet.columns]})
    return {'sets': sets, 'tables': tables, 'idle': [relative_path(f, p.root) for f in p.idle], 'left': [{'file': place_of(Src(l.file, 0, ''), p), 'why': l.why, 'line': l.src.line if l.src else 0} for l in p.left], 'used': p.used,
            'files': len(p.files)}


class Tab:
    """What one browser tab works on."""

    def __init__(self):
        self.project = self.doc = None
        self.n, self.name = 0, ''
        self.reader, self.lock = Reader(), threading.Lock()


class Server(http.server.ThreadingHTTPServer):
    """Listens on this computer only, and every address carries a secret, so that other people on a shared machine stay out."""
    daemon_threads = True
    allow_reuse_address = os.name != 'nt'                       # Windows would let two programs share the port
    folder = once = ''

    def __init__(self, port=8765, start=None):
        super().__init__(('127.0.0.1', port), Handler)
        self.token, self.tabs, self.folder = secrets.token_urlsafe(16), {}, tempfile.mkdtemp(prefix='qm2paper-')
        self.papers = itertools.count(1)                        # every paper that is shown has a number
        self.start = start or {'path': os.getcwd()}

    def server_bind(self):
        socketserver.TCPServer.server_bind(self)                # HTTPServer would ask the network for the name of this computer, half a minute on a Mac
        self.server_name, self.server_port = self.server_address

    @property
    def address(self):
        return 'http://127.0.0.1:%d/?t=%s' % (self.server_address[1], self.token)

    def invitation(self):
        """An address for the command that starts a browser. Everybody on this computer can see it there, so it is good for one visit only."""
        self.once = secrets.token_urlsafe(16)
        return 'http://127.0.0.1:%d/?once=%s' % (self.server_address[1], self.once)

    def server_close(self):
        super().server_close()
        if self.folder:                                         # none yet if the port is in use
            shutil.rmtree(self.folder, ignore_errors=True)

    def close(self):
        """Stop it from another thread."""
        self.shutdown()
        self.server_close()

    def handle_error(self, request, client_address):
        if not isinstance(sys.exc_info()[1], ConnectionError):  # a page that was closed is no error
            super().handle_error(request, client_address)

    def private(self, path):
        """Whether it is in the folder of the uploads, which means nothing to anybody else."""
        return str(path).startswith(self.folder + os.sep)

    def tab(self, name):
        name = re.sub(r'\W', '', name)[:40]
        if name not in self.tabs:
            while len(self.tabs) > 7:
                del self.tabs[next(iter(self.tabs))]
            self.tabs[name] = Tab()
        return name, self.tabs[name]


class Handler(http.server.BaseHTTPRequestHandler):
    server_version, sys_version = 'qm2paper', ''

    def log_message(self, *a):
        pass

    def answer(self, status, body, kind='application/json; charset=utf-8', **head):
        body = body if isinstance(body, bytes) else (body if isinstance(body, str) else json.dumps(body, ensure_ascii=False)).encode()
        self.send_response(status)
        head = {k.replace('_', '-'): v for k, v in head.items()}
        for k, v in dict({'Content-Type': kind, 'Content-Length': len(body), 'Cache-Control': 'no-store', 'X-Content-Type-Options': 'nosniff',
                          'Referrer-Policy': 'no-referrer'}, **head).items():
            self.send_header(k, str(v))
        self.end_headers()
        self.wfile.write(body)

    def allowed(self, given, secret):
        host = re.sub(r':\d+$', '', self.headers.get('Host', ''))
        if host in ('127.0.0.1', 'localhost', '[::1]') and secret and secrets.compare_digest(given.encode(), secret.encode()):
            return True
        self.close_connection = True
        if self.command == 'POST':
            self.answer(403, {'error': 'This page belongs to an earlier start of qm2paper. Open the address it printed in the terminal.'})
        else:
            self.answer(403, 'Open the address that qm2paper printed in the terminal.', 'text/plain; charset=utf-8')
        return False

    def do_GET(self):
        url = urllib.parse.urlsplit(self.path)
        query = dict(urllib.parse.parse_qsl(url.query))
        if 'once' in query:
            if self.allowed(query['once'], self.server.once):
                self.server.once = ''
                self.answer(302, '', 'text/plain', Location='/?t=' + self.server.token)
            return
        if not self.allowed(query.get('t', ''), self.server.token):
            return
        policy = "default-src 'none'; style-src 'unsafe-inline'; script-src 'unsafe-inline'; img-src data: blob:; connect-src 'self'; base-uri 'none'"       # it may stand in a frame, as in the preview of VS Code: nobody else knows the token
        if url.path == '/':
            facts = {'token': self.server.token, 'start': self.server.start, 'host': socket.gethostname(), 'marks': [w.decode() for w, _ in READERS + UNREAD],
                     'example': EXAMPLE if os.path.isdir(EXAMPLE) else '', 'units': list(UNITS)}
            page = WINDOW.replace('/*FACTS*/', json.dumps(facts).replace('</', '<\\/')).replace('/*TO_PNG*/', TO_PNG)
            self.answer(200, page, 'text/html; charset=utf-8', Content_Security_Policy=policy)
        else:
            self.answer(404, 'Not found', 'text/plain')

    def do_POST(self):
        url = urllib.parse.urlsplit(self.path)
        query = dict(urllib.parse.parse_qsl(url.query))
        if not self.allowed(self.headers.get('X-Token', ''), self.server.token):
            return
        size, action = int(self.headers.get('Content-Length') or 0), url.path.rpartition('/')[2]
        try:
            if action == 'upload':
                return self.answer(200, self.upload(query, size))
            if size > 2 ** 28:
                raise InputError('Too much data.')
            body = self.rfile.read(size)
            if len(body) < size:
                raise ConnectionError
            data = json.loads(body or b'{}')
            name, tab = self.server.tab(self.headers.get('X-Tab', ''))
            if action == 'progress':
                self.answer(200, {'done': tab.reader.done, 'total': tab.reader.total})
            elif action == 'folder':
                self.answer(200, look(data.get('path')))
            elif action == 'paper':
                with tab.lock:
                    self.answer(200, self.paper(name, tab, data))
            elif action == 'export':
                with tab.lock:
                    self.answer(200, self.export(name, tab, data), 'application/octet-stream', X_Notes=urllib.parse.quote(' '.join(tab.project.notes)))
            else:
                self.answer(404, {'error': 'Not found'})
        except (InputError, BrowserError) as e:
            self.answer(400, {'error': str(e), 'print': isinstance(e, BrowserError)})      # print: the page can still print by itself
        except ConnectionError:
            raise
        except Exception as e:
            traceback.print_exc()
            self.answer(500, {'error': 'This went wrong inside qm2paper: %s: %s' % (type(e).__name__, e)})

    def upload(self, query, size):
        """A file from another computer. It lands in a private folder that is deleted at the end."""
        name, _ = self.server.tab(self.headers.get('X-Tab', ''))
        root = os.path.join(self.server.folder, name or '0', re.sub(r'\W', '', query.get('batch', '0')) or '0', 'outputs')
        parts = [re.sub(r'[<>:"|?*\x00-\x1f]', '_', x) for x in re.split(r'[\\/]+', query.get('name', '')) if x not in ('', '.', '..')] or ['file']
        root = os.path.abspath(root)                            # not realpath: on Windows its answer changes while another file makes the folder
        path = os.path.abspath(os.path.join(root, *parts))
        if not path.startswith(root + os.sep):
            raise InputError('This name is not possible: %s' % query.get('name', ''))
        os.makedirs(os.path.dirname(path), exist_ok=True)
        with open(path, 'wb') as f:
            while size > 0:
                piece = self.rfile.read(min(size, 2 ** 20))
                if not piece:
                    raise InputError('The transfer of %s broke off.' % parts[-1])
                f.write(piece)
                size -= len(piece)
        return {'path': path}

    def paper(self, name, tab, data):
        """Work the input out and keep the result for the preview and the downloads. If the input is wrong, the last one stays."""
        spec = data.get('spec') or {}
        if not isinstance(spec, dict):
            raise InputError('The input is not a JSON object like {"folder": "..."}.')
        spec = dict(spec)
        batch = spec.pop('uploaded', None)
        if batch:
            folder = os.path.join(self.server.folder, name, re.sub(r'\W', '', str(batch)) if batch is not True else '0', 'outputs')
            inside = os.listdir(folder) if os.path.isdir(folder) else []
            if not inside:
                raise InputError('No output of a program that qm2paper knows was found in there.')
            single = len(inside) == 1 and os.path.isdir(os.path.join(folder, inside[0]))
            spec['folder'] = os.path.join(folder, inside[0]) if single else folder
        before = spec if isinstance(spec.get('sets'), list) and (any(map(unused, spec['sets'])) or any(t.get('unused') is True for t in spec.get('tables') or ())) else None
        if before:
            spec = without_unused(spec)
        try:
            p = load(data['json'] if data.get('json') else spec, reader=tab.reader, **data.get('options') or {})
        except InputError as e:
            if self.server.private(spec.get('folder')):
                e.args = str(e).replace(spec['folder'], os.path.basename(spec['folder'])),
            raise
        behind = [itertools.count(len(before[k]) if before and before.get(k) else 0) for k in ('sets', 'tables')]            # the places of what was added
        places = [[x.remarks.pop(PLACE) if PLACE in x.remarks else next(n) for x in given] for n, given in zip(behind, (p.sets, p.tables))]
        d = compose(p)
        tab.project, tab.doc, tab.n = p, d, next(self.server.papers)
        tab.name = os.path.basename(p.root) if p.files else 'numbers'
        if tab.name == 'outputs' and self.server.private(p.root) and not p.used:         # tables that came without a folder
            tab.name = the_table(p) or 'tables'
        shown, spec = view(p), json.loads(as_input(p, p.root, whole=True))
        for given, at in zip((shown['sets'], shown['tables']), places):
            for x, k in zip(given, at):
                x['at'] = k
        if before:
            files = {file_of(f) for g in before['sets'] for x in unused(g) for f in x.get('files', ())}
            shown['left'] = [x for x, l in zip(shown['left'], p.left) if l.why != BY_HAND or relative_path(file_of(l.file), p.root) not in files]
            spec = with_unused(spec, before, *places)
            out = [t.get('file') for t in spec.get('tables', ()) if t.get('unused') is True]
            out = {f for x in out for y in (x if isinstance(x, list) else [x]) for f in (y.values() if isinstance(y, dict) else [y])}
            shown['idle'] = [f for f in shown['idle'] if f not in out]
        return dict(shown, n=tab.n, page=d.html(), name=tab.name, place='' if self.server.private(p.root) or not p.files else p.root, pdf=bool(browser()), spec=spec)

    def export(self, name, tab, data):
        if data.get('n', tab.n) != tab.n:                       # made for a copy of this browser tab, or forgotten because there are many
            self.paper(name, tab, data)
        if not tab.project:
            raise InputError('There is no paper yet.')
        kind = data.get('kind')
        if kind not in ('pdf', 'docx', 'json', 'zip'):
            raise InputError('Unknown kind of file: %s' % kind)
        p, pictures = tab.project, [base64.b64decode(x) for x in data.get('png') or ()]
        hidden = not all(x.startswith(b'\x89PNG') for x in pictures)          # the page got nothing from its browser
        pictures = [] if hidden else [sized(x) for x in pictures]
        with scratch(self.server.folder) as tmp:
            folder = os.path.join(tmp, tab.name + '_paper')
            p.notes = []
            alone = os.path.basename(p.root) == 'outputs'       # files that came without a folder
            out = write(p, tab.doc, folder, FORMATS if kind == 'zip' else [kind], pictures, ('.' if alone and not p.used else tab.name) if self.server.private(p.root) else p.root)
            if hidden and not browser():
                p.notes.append('No PNG figures, because this browser does not let the page read what it draws. Word shows the figures all the same, other programs may not.')
            if kind not in out and kind != 'zip':
                raise BrowserError(' '.join(p.notes))
            if kind != 'zip':
                with open(out[kind], 'rb') as f:
                    return f.read()
            data = io.BytesIO()
            with zipfile.ZipFile(data, 'w', zipfile.ZIP_DEFLATED) as z:
                for path in p.made:                             # not from a listing: a network disk may show the folder late
                    z.write(path, os.path.relpath(path, tmp))
            return data.getvalue()


EXAMPLE = os.path.join(os.path.dirname(os.path.realpath(__file__)), 'examples', 'diels-alder')


def opening(source, options=None):
    """What the window starts with."""
    if source is None:
        start = {'path': os.getcwd()}
    elif isinstance(source, dict):
        start = {'spec': source}
    elif os.path.isdir(source):
        start = {'spec': {'folder': os.path.abspath(source)}}
    elif str(source).lower().endswith('.json') and os.path.isfile(source):
        start = {'json': os.path.abspath(source)}
    elif os.path.isfile(source):
        start = {'spec': {'files': [os.path.abspath(source)]}}
    else:
        raise InputError('Not found: %s' % source)
    return dict(start, options=options or {})


@contextlib.contextmanager
def end_with_the_terminal(server):
    """Ctrl+C ends the server, and so does closing the terminal: what was uploaded must not stay behind."""
    def end(*_):
        for x in before:
            signal.signal(x, signal.SIG_IGN)                    # a second one would break off the cleaning
        raise KeyboardInterrupt

    def closed(kind):                                           # Windows ends the program as soon as this returns
        if kind > 1:                                            # 0 and 1 are Ctrl+C and Ctrl+Break, which come as signals
            shutil.rmtree(server.folder, ignore_errors=True)
        return 0
    before = {x: signal.getsignal(x) for x in (getattr(signal, name, None) for name in ('SIGINT', 'SIGTERM', 'SIGHUP', 'SIGBREAK')) if x}
    before = {x: old for x, old in before.items() if old in (signal.SIG_DFL, signal.default_int_handler)}
    for x in before:
        signal.signal(x, end)
    if os.name == 'nt':
        import ctypes
        server.closed = ctypes.WINFUNCTYPE(ctypes.c_int, ctypes.c_uint)(closed)     # kept, or it would be gone when Windows calls it
        ctypes.windll.kernel32.SetConsoleCtrlHandler(server.closed, 1)
    try:
        yield
    except KeyboardInterrupt:
        print()
    finally:
        server.server_close()
        if os.name == 'nt':
            ctypes.windll.kernel32.SetConsoleCtrlHandler(server.closed, 0)
        for x, old in before.items():                           # whoever opened the window from Python goes on
            signal.signal(x, old)


def serve(source=None, port=0, options=None):
    """Open the browser interface and stay until Ctrl+C."""
    start = opening(source, options)
    try:
        server = Server(port or 8765, start)
    except OSError:
        if port:
            raise InputError('Port %d is in use.' % port)
        server = Server(0, start)
    with end_with_the_terminal(server):
        if os.name == 'nt' or sys.platform == 'darwin' or any(x in os.environ for x in ('BROWSER', 'DISPLAY', 'WAYLAND_DISPLAY')):
            threading.Thread(target=webbrowser.open, args=(server.invitation(),), daemon=True).start()
        print('QM2Paper runs at\n\n  %s\n' % server.address)
        if 'SSH_CONNECTION' in os.environ:
            here = server.server_address[1]
            print('To open it from your own computer, run this there first (VS Code does it by itself):\n\n  ssh -L %d:127.0.0.1:%d %s@%s\n' % (
                here, here, getpass.getuser(), socket.gethostname()))
        print('Ctrl+C stops it.', flush=True)
        server.serve_forever()
    return 0


WINDOW = r'''<!DOCTYPE html>
<html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>QM2Paper</title>
<style>
:root{--stage:#ececed;--card:#fff;--raised:#f4f4f5;--line:rgba(23,23,23,.1);--ink:#171717;--second:#525252;--muted:#6e6e73;--accent:#1d62b3;--wrong:#b42318;
--ease:cubic-bezier(.22,1,.36,1);--mono:ui-monospace,SFMono-Regular,Menlo,Consolas,"Liberation Mono",monospace;color-scheme:light;
--down:url("data:image/svg+xml,%3Csvg xmlns='http://www.w3.org/2000/svg' width='16' height='16' fill='none' stroke='%236e6e73' stroke-width='1.5'%3E%3Cpath d='m4 6 4 4 4-4'/%3E%3C/svg%3E")}
*{box-sizing:border-box}
[hidden]{display:none!important}
html,body{height:100%}
body{margin:0;display:grid;grid:56px minmax(0,1fr)/336px minmax(0,1fr);background:var(--card);color:var(--ink);font:400 14px/20px system-ui,-apple-system,"Segoe UI","Noto Sans",Arial,sans-serif}
button,input,textarea,select{font:inherit;color:inherit;margin:0}
:focus-visible{outline:2px solid var(--accent);outline-offset:1px}
header{grid-column:1/-1;display:flex;align-items:center;gap:8px;min-height:56px;padding:0 16px 0 20px;border-bottom:1px solid var(--line)}
header b{font-size:16px;font-weight:600}
#where{flex:1;min-width:0;margin-left:12px;overflow:hidden;text-overflow:ellipsis;white-space:nowrap;color:var(--muted);font:12px/16px var(--mono)}
button{height:32px;padding:0 12px;border:1px solid var(--line);border-radius:8px;background:var(--card);cursor:pointer;white-space:nowrap;transition:background-color .15s var(--ease),transform .15s var(--ease)}
button:hover{background:var(--raised)}
button:active{transform:scale(.98)}
#get{display:flex;align-items:center;gap:8px;margin-left:8px;color:var(--muted)}
button:disabled{cursor:default;color:var(--muted);transform:none}
button.main{border-color:var(--ink);background:var(--ink);color:#fff}
button.main:hover{background:#333}
button.main:disabled{border-color:transparent;background:#d6d6d8;color:var(--second)}
button.plain{border-color:transparent;background:none;color:var(--second)}
button.plain:hover{background:var(--raised)}
aside{overflow:auto;padding:20px 16px 40px;border-right:1px solid var(--line);scrollbar-width:thin}
h2{margin:0 0 8px;font-size:14px;line-height:20px;font-weight:500}
h2 span{color:var(--muted);font-weight:400;margin-left:4px}
section{margin-top:28px}
label{display:block;margin-top:12px;color:var(--second);font-size:12px;line-height:16px}
label:first-child{margin-top:0}
input[type=text],textarea{display:block;width:100%;height:36px;margin-top:4px;padding:0 12px;border:1px solid var(--line);border-radius:8px;background:var(--card);color:var(--ink);font-size:14px;line-height:20px}
textarea{height:56px;padding:7px 12px;resize:vertical}
select{height:32px;width:100%;margin-top:4px;padding:0 28px 0 10px;border:1px solid var(--line);border-radius:8px;color:var(--ink);font-size:13px;appearance:none;background:var(--card) var(--down) no-repeat right 8px center;overflow:hidden;text-overflow:ellipsis}
details{margin-top:12px}
summary{display:flex;align-items:center;gap:8px;height:32px;margin:0 -8px;padding:0 8px;border-radius:8px;font-weight:500;cursor:pointer;list-style:none}
summary::-webkit-details-marker{display:none}
summary:hover{background:var(--raised)}
summary:after{content:"";width:16px;height:16px;margin:0 8px 0 auto;background:var(--down)}
details[open] summary:after{transform:scaleY(-1)}
summary span{color:var(--muted);font-size:12px;font-weight:400}
details p{margin:4px 0 12px;color:var(--muted);font-size:12px;line-height:16px}
details textarea{height:120px;font-size:13px;line-height:18px}
@supports (field-sizing:content){textarea,details textarea{field-sizing:content;height:auto;min-height:56px;max-height:70vh}} /* as high as the text */
.pair{display:grid;grid-template-columns:minmax(0,1fr) minmax(0,1fr);gap:0 8px;margin-top:12px}
.pair label{margin-top:0}
.pair input[type=text]{height:32px;padding:0 10px;font-size:13px}
.check{display:flex;align-items:center;gap:8px;margin-top:12px;color:var(--ink);font-size:13px;line-height:20px;cursor:pointer}
.check input{width:16px;height:16px;accent-color:var(--ink)}
svg.i{width:16px;height:16px;flex:none;fill:none;stroke:currentColor;stroke-width:1.5;stroke-linecap:round;stroke-linejoin:round}
.head{display:flex;align-items:center;gap:8px;margin-bottom:4px}
.head h2,.head input{flex:1;min-width:0;margin:0}
.head select{width:auto;margin:0;height:28px;border-color:transparent;color:var(--second);background-color:transparent}
.head select:hover{background-color:var(--raised)}
.bare{height:28px!important;margin:0!important;padding:0 8px!important;border-color:transparent!important;border-radius:6px!important;background:none!important}
.bare:hover{background:var(--raised)!important}
.bare:focus{background:var(--card)!important}
.head .bare{margin-left:-8px!important;font-weight:500}
.rows{margin:0 -8px;overflow-anchor:none}
.row{display:grid;grid-template-columns:20px minmax(0,1fr) auto auto 28px;align-items:center;height:32px;border-radius:8px;background:var(--card);transition:background-color .15s var(--ease)}
.row.moving{position:relative;z-index:2;box-shadow:0 8px 24px rgba(0,0,0,.12)}
.row .grip{display:grid;place-items:center;height:32px;color:#b9b9be;cursor:grab;touch-action:none}
.row:hover .grip{color:var(--muted)}
.row output{padding-left:8px;font-size:13px;font-variant-numeric:tabular-nums;text-align:right}
.row output+output{min-width:56px;max-width:112px;overflow:hidden;text-overflow:ellipsis;white-space:nowrap;color:var(--muted)}
.row button,.head button,.item button{width:24px;height:24px;margin-left:4px;padding:0;display:grid;place-items:center;border:0;border-radius:6px;background:none;color:var(--muted);opacity:0}
.head button{margin:0 -4px 0 -8px}
.row:hover button,.row button:focus-visible,.head:hover button,.head button:focus-visible{opacity:1}
.row button:hover,.head button:hover{background:var(--raised);color:var(--ink)}
.files{margin:0 0 4px 20px;color:var(--muted);font:11px/16px var(--mono);overflow-wrap:anywhere}
ul{margin:0;padding:0;list-style:none}
.notes li{margin-top:8px;padding-left:12px;border-left:2px solid #d9a441;color:var(--second);font-size:13px;line-height:18px}
.item{display:grid;grid-template-columns:minmax(0,1fr) auto;gap:0 8px;margin-top:8px;font-size:12px;line-height:16px;color:var(--muted)}
.item b{font:400 12px/16px var(--mono);color:var(--second);overflow-wrap:anywhere}
.item button{width:auto;height:24px;padding:0 8px;opacity:1;color:var(--accent);font-size:12px}
.item button:hover{background:var(--raised)}
.list{margin:8px -8px 0}
.list button{display:flex;align-items:center;gap:8px;width:100%;padding:0 8px;border:0;background:none;text-align:left}
.list button:hover{background:var(--raised)}
.list button svg{color:var(--muted)}
.list span{flex:1;min-width:0;overflow:hidden;text-overflow:ellipsis}
.list small{color:var(--muted);font:12px/16px var(--mono)}
.foot{position:sticky;bottom:-40px;margin:16px -16px -40px;padding:12px 16px 20px;background:var(--card);border-top:1px solid var(--line)}
.foot button{width:100%;height:36px}
.wrong{margin:12px 0 0;color:var(--wrong);font-size:13px;line-height:18px;overflow-wrap:anywhere}
#stage{position:relative;overflow:hidden;background:var(--stage)}
#stage iframe{position:absolute;left:0;top:0;width:100%;height:100%;border:0;background:var(--stage)}
.sheet{position:absolute;left:50%;top:32px;bottom:-16px;width:min(794px,100% - 64px);transform:translateX(-50%);display:flex;flex-direction:column;align-items:flex-start;padding:min(18vh,144px) 80px 0;background:#fff;box-shadow:0 1px 3px rgba(0,0,0,.1)}
.sheet h1{max-width:13em;margin:0 0 16px;font-size:32px;line-height:38px;font-weight:500;letter-spacing:-.01em;text-wrap:balance}
.sheet p{max-width:31em;margin:0 0 24px;color:var(--second);font-size:15px;line-height:24px}
.sheet div{display:flex;flex-wrap:wrap;gap:8px}
.sheet div button{height:36px;padding:0 16px}
.sheet:after{content:"";position:absolute;inset:16px;border:1.5px dashed transparent;border-radius:8px;pointer-events:none}
body.over .sheet:after{border-color:var(--accent);background:rgba(37,125,224,.05)}
body.over #stage iframe{opacity:.4}
#stage iframe.off,#stage.busy iframe{visibility:hidden}
#wait{position:absolute;left:50%;top:40%;width:240px;transform:translate(-50%,-50%);font-size:14px;color:var(--second);text-align:center;font-variant-numeric:tabular-nums}
#wait i{display:block;height:3px;margin-top:12px;border-radius:2px;background:rgba(23,23,23,.12);overflow:hidden}
#wait i:after{content:"";display:block;height:100%;background:var(--ink);transform-origin:left;transform:scaleX(var(--part,0));transition:transform .2s var(--ease)}
#wrong{position:absolute;left:50%;bottom:24px;transform:translateX(-50%);max-width:min(560px,100% - 48px);padding:12px 16px;border:1px solid var(--line);border-radius:10px;background:#fff;box-shadow:0 8px 24px rgba(0,0,0,.1);color:var(--wrong);font-size:13px;overflow-wrap:anywhere;z-index:3}
@media(max-width:860px){body{grid:auto auto 1fr/minmax(0,1fr);height:auto;min-height:100%}header{position:sticky;top:0;flex-wrap:wrap;gap:4px 8px;padding:8px 16px 8px 20px;background:var(--card);z-index:4}aside{border-right:0;border-bottom:1px solid var(--line);overflow:visible}
.foot{position:static}#stage{height:85vh}#where{display:none}#get{margin:0;flex-wrap:wrap}header b{flex:1}.sheet{padding:48px 24px 0}.sheet h1{font-size:26px;line-height:32px}}
@media(prefers-reduced-motion:reduce){*{transition:none!important}}
@media print{body{display:block}body>*{display:none!important}body:before{content:'To print the paper, use the PDF button.'}} /* from the menu of the browser, where only the window can be printed */
</style></head><body>
<header id="top"><b>QM2Paper</b><span id="where"></span><button class="plain" id="again" hidden>Open another</button><span id="get" hidden>Download <button class="main" id="pdf">PDF</button><button id="docx">Word</button><button id="zip" title="PDF, Word, HTML, figures, numbers as CSV, structures and the input as JSON">All files</button></span></header>
<aside id="side"></aside>
<div id="stage"><div class="sheet" id="empty"><h1>Drop output files or tables here</h1>
<p>Outputs of Gaussian, ORCA, NWChem, Psi4, QUICK and xTB, or tables such as a PMF along a CV, as CSV or Excel files. Cells copied from a spreadsheet can be pasted. The paper comes with its figures, tables and references, and every number shows the file and line it was read from.</p>
<div><button class="main" id="pickfolder">Choose a folder</button><button id="pickfiles">Choose files</button><button class="plain" id="example" hidden>Open the example</button></div></div>
<div id="wait" role="status" hidden><span></span><i></i></div><div id="wrong" role="alert" hidden></div></div>
<input type="file" id="folderinput" webkitdirectory multiple hidden><input type="file" id="filesinput" multiple hidden>
<script>
const F=/*FACTS*/;
/*TO_PNG*/
const $=id=>document.getElementById(id),side=$('side'),stage=$('stage');
let keep={};try{keep=sessionStorage}catch(e){} // somebody may forbid pages to store anything
function store(text){try{keep.spec=text}catch(e){delete keep.spec}} // or there is no room for it: then a reload starts again
const tab=keep.tab||(keep.tab=Math.random().toString(36).slice(2));
if(keep.token!==F.token){if(F.start.spec||F.start.json)delete keep.spec;keep.token=F.token} // another start in the same tab: its own input counts
let spec=null,shown=null,edits=0,made=0,typed=false,sending=false,dragging=false,timer=0; // edits: changes so far, made: those that the paper has
let good=''; // the input of the paper that is shown

// icons: Lucide, ISC licence
const ICONS={folder:'<path d="M20 20a2 2 0 0 0 2-2V8a2 2 0 0 0-2-2h-7.9a2 2 0 0 1-1.69-.9L9.6 3.9A2 2 0 0 0 7.93 3H4a2 2 0 0 0-2 2v13a2 2 0 0 0 2 2Z"/>',
up:'<path d="M14 9 9 4 4 9"/><path d="M20 20h-7a4 4 0 0 1-4-4V4"/>',file:'<path d="M15 2H6a2 2 0 0 0-2 2v16a2 2 0 0 0 2 2h12a2 2 0 0 0 2-2V7Z"/><path d="M14 2v4a2 2 0 0 0 2 2h4"/>',
x:'<path d="M18 6 6 18"/><path d="m6 6 12 12"/>',grip:'<circle cx="9" cy="12" r="1"/><circle cx="9" cy="5" r="1"/><circle cx="9" cy="19" r="1"/><circle cx="15" cy="12" r="1"/><circle cx="15" cy="5" r="1"/><circle cx="15" cy="19" r="1"/>'};
function icon(name){const t=document.createElement('template');t.innerHTML='<svg class="i" viewBox="0 0 24 24" aria-hidden="true">'+ICONS[name]+'</svg>';return t.content.firstChild}
function h(tag,props,...kids){const [name,...cls]=tag.split('.'),e=document.createElement(name);if(cls.length)e.className=cls.join(' ');e.on={};
for(const [k,v] of Object.entries(props||{})){if(v==null)continue;if(k.startsWith('on')){e.on[k.slice(2)]=v;e.addEventListener(k.slice(2),x=>x.currentTarget.on[x.type](x))}else if(k in e||k==='key')e[k]=v;else e.setAttribute(k,v)}
e.append(...kids.flat().filter(x=>x!=null&&x!==false&&x!==''));return e}
// bring what is on the page up to date in place: what somebody is typing in, has open or is pressing must not be exchanged, nor become that of another row (key)
function renew(a,kids){let x=a.firstChild; // from one to the next: childNodes[k] and children[k] may give an old answer in Safari
const drop=()=>{const next=x.nextSibling;x.remove();x=next};
for(const b of kids){while(x&&x.key&&!kids.some(k=>k.key===x.key))drop();
let y=x;while(b.key&&y&&y.key!==b.key)y=y.nextSibling;
if(!y){a.insertBefore(b,x);continue}if(y===x)x=x.nextSibling;else a.insertBefore(y,x);become(y,b)}
while(x)drop()}
function become(a,b){if(a.nodeName!==b.nodeName||String(Object.keys(a.on||{}))!==String(Object.keys(b.on||{})))return a.replaceWith(b);
if(a.nodeType===3){if(a.data!==b.data)a.data=b.data;return}
const {value,checked}=b;a.on=b.on;a.key=b.key;for(const {name} of [...a.attributes])if(name!=='style'&&!b.hasAttribute(name))a.removeAttribute(name);
for(const {name,value} of b.attributes)if(a.getAttribute(name)!==value)a.setAttribute(name,value);
renew(a,[...b.childNodes]);if(a.checked!==checked)a.checked=checked;if(a.value!==value&&!(a===document.activeElement&&/^text/.test(a.type)))a.value=value}

async function ask(path,body){const r=await fetch('/api/'+path,{method:'POST',headers:{'X-Token':F.token,'X-Tab':tab},body}).catch(()=>{throw new Error('qm2paper has stopped. Start it again in the terminal.')});
if(!r.ok){const j=await r.json();throw Object.assign(new Error(j.error),{print:j.print,status:r.status})}return r}
async function api(action,data,blob){const r=await ask(action,JSON.stringify(data||{}));if(!blob)return r.json();wrong(decodeURIComponent(r.headers.get('X-Notes')||''));return r.blob()}
function wrong(text){$('wrong').textContent=text||'';$('wrong').hidden=!text}
function wait(text,part){$('wait').hidden=!text;$('wait').firstChild.textContent=text||'';$('wait').style.setProperty('--part',part||0);
side.inert=$('get').inert=!!text;stage.classList.toggle('busy',!!text);$('empty').hidden=!!(text||shown)}
const sleep=ms=>new Promise(y=>setTimeout(y,ms));

// ---- finding the outputs
async function go(path,note){let at;const tell=text=>{let w=side.querySelector('.wrong');if(!w)side.querySelector('form').after(w=h('p.wrong',{}));w.textContent=text};
try{at=await api('folder',{path})}catch(e){if(side.querySelector('form'))return tell(e.message);return path==='/'?wrong(e.message):go('/',e.message)}
const field=h('input',{type:'text',value:at.path,spellcheck:false,'aria-label':'Folder'}),line=(i,name,run,n)=>h('button',{type:'button',onclick:run,title:name},icon(i),h('span',{},name),n?h('small',{},n):null);
side.replaceChildren(h('h2',{},'Folders on '+F.host),h('form',{onsubmit:e=>{e.preventDefault();go(field.value)}},field),
h('div.list',{},at.parent&&line('up','Up',()=>go(at.parent)),at.folders.map(f=>line('folder',f.name,()=>go(f.path),f.outputs)),at.inputs.map(f=>line('file',f.name,()=>start({json:f.path}))),at.tables.map(f=>line('file',f.name,()=>start({spec:{files:[f.path]}})))),
h('div.foot',{},h('button.main',{type:'button',onclick:()=>start({spec:{folder:at.path}})},at.outputs?'Make the paper from '+at.outputs+(at.outputs>1?' files':' file'):'Make the paper')));
side.scrollTop=0;if(note)tell(note)}
function first(){spec=shown=null;made=edits;clearTimeout(timer);delete keep.spec;frame.className='off';$('again').hidden=$('get').hidden=true;$('where').textContent='';document.title='QM2Paper';wait();wrong()}
async function start(data){await flush();wrong();wait('Reading the files'); // whatever goes wrong, the paper that is open stays
const poll=setInterval(async()=>{try{const p=await api('progress');if(p.total&&!$('wait').hidden)wait('Reading '+p.done+' of '+p.total+' files',p.done/p.total)}catch(e){}},250);
try{const got=await api('paper',Object.assign({options:F.start.options},data));made=edits;frame.className='off';side.replaceChildren();side.scrollTop=0;accept(got)}
catch(e){wrong(e.message);if(!side.firstChild)go(data.spec&&data.spec.folder||F.start.path||'')}finally{clearInterval(poll);wait()}}

async function collect(entry,path,out){if(entry.isFile)out.push([path+entry.name,await new Promise((y,n)=>entry.file(y,n))]);
else{const r=entry.createReader();for(;;){const some=await new Promise((y,n)=>r.readEntries(y,n));if(!some.length)break;for(const e of some)await collect(e,path+entry.name+'/',out)}}}
async function isOutput(file){if(!file.size)return false;if(/\.gz$/i.test(file.name))return true;const b=new Uint8Array(await file.slice(0,2).arrayBuffer());if((b[0]==255&&b[1]==254)||(b[0]==254&&b[1]==255))return true;
const head=await file.slice(0,300000).text();return F.marks.some(m=>head.includes(m))}
async function send(files){wrong();if(files.length===1&&/\.json$/i.test(files[0][0])){let given;try{given=JSON.parse(await files[0][1].text())}catch(e){return wrong(files[0][0]+' is not valid JSON: '+e.message)}return start({spec:given})}
try{const batch=Math.random().toString(36).slice(2),named=[],maybe=[];let good=[],n=0,done=0,at=0;
for(const f of files){if(n++%20==0)wait('Looking through '+files.length+' files',n/files.length);const [name,file]=f,alone=!name.includes('/'); // alone: chosen by name, not with a folder
if(name.split('/').some(x=>x[0]==='.'||x.startsWith('~$'))||!file.size)continue;
if(await isOutput(file)||/\.(csv|tsv|xvg|xls[xm])$/i.test(name)||alone&&/\.(dat|txt|out)$/i.test(name))good.push(f);else if(/\.(dat|txt|out)$/i.test(name))maybe.push(f)}
if(!good.length)good=maybe;
const book=files.find(f=>/\.(xlsb?|ods|numbers)$/i.test(f[0]));
if(!good.length)throw new Error(book?book[0]+' is a workbook. Save the sheet as CSV first, or copy its cells and paste them here.':'None of these files is a table or an output of Gaussian, ORCA, NWChem, Psi4, QUICK or xTB.');
const one=async()=>{while(at<good.length){const [name,file]=good[at++],r=await ask('upload?batch='+batch+'&name='+encodeURIComponent(name),file);if(!name.includes('/'))named.push((await r.json()).path);
wait('Copying '+(++done)+' of '+good.length+' files',done/good.length)}};
await Promise.all([one(),one(),one(),one()]);await start({spec:{uploaded:batch,...named.length&&{files:named}}})}catch(e){wrong(e.message)}finally{wait()}}
// cells from a spreadsheet are a table too
const typing=e=>/^(INPUT|TEXTAREA)$/.test(e.target.nodeName),pastes=e=>{if(!typing(e))e.preventDefault()}; // Safari offers "Paste" outside a field if the page says so
function paste(e){const text=e.clipboardData.getData('text/plain');if(typing(e)||!$('wait').hidden||!/\d/.test(text)||!/\S\s*\n.*\S/.test(text))return;
e.preventDefault();send([['table.'+(text.includes('\t')?'tsv':'csv'),new File([text],'table')]])}
addEventListener('beforepaste',pastes);addEventListener('paste',paste);
const over=yes=>document.body.classList.toggle('over',yes),files=e=>[...e.dataTransfer.types].includes('Files'); // words that are dragged go their own way
const above=e=>{if(files(e)){e.preventDefault();over(true)}};
addEventListener('dragover',above);
addEventListener('dragleave',e=>{if(!e.relatedTarget)over(false)});
addEventListener('drop',async e=>{if(!files(e))return;e.preventDefault();over(false);const out=[],got=[...e.dataTransfer.items].filter(i=>i.kind==='file').map(i=>{const x=i.webkitGetAsEntry&&i.webkitGetAsEntry();return x&&x.isDirectory?x:i.getAsFile()}).filter(Boolean);
if(!got.length||!$('wait').hidden)return;
try{wait('Looking through the files');for(const x of got)if(x.isDirectory)await collect(x,'',out);else out.push([x.name,x]);await send(out)}catch(e){wrong(e.message)}finally{wait()}});
for(const [button,input] of [['pickfolder','folderinput'],['pickfiles','filesinput']]){$(button).onclick=()=>$(input).click();$(input).onchange=e=>{const f=[...e.target.files].map(x=>[x.webkitRelativePath||x.name,x]);e.target.value='';if(f.length)send(f)}}

// ---- the paper
function accept(got){shown=got;spec=got.spec;store(good=JSON.stringify(spec));$('again').hidden=$('get').hidden=false;$('where').textContent=got.place||got.name;document.title=got.name+' · QM2Paper';$('empty').hidden=true;wrong();panel();preview()}
// always the same frame: Safari forgets what can be undone when one comes, goes or loads. It is written at once, so nothing is seen in between
const frame=h('iframe.off',{title:'The paper',name:'paper'+Math.random()}),size=h('style',{media:'screen'});let scale=1;stage.append(frame); // Safari gives a frame of the same name its old address back, after the paper is in it
// the paper as wide as there is room for. It scales itself: Safari draws the page of a scaled frame at its own size and stretches that, and with zoom Firefox misplaces the text of the figures
function fit(){const w=stage.clientWidth,page=frame.contentWindow,y=page.scrollY/scale;scale=w>760?Math.min(1.35,Math.max(.7,(w-56)/794)).toFixed(3):1;
size.textContent=scale===1?'':'body{position:absolute;width:calc(100%/'+scale+');transform:scale('+scale+');transform-origin:0 0}main{width:210mm}';page.scrollTo(0,y*scale)}
fit();new ResizeObserver(fit).observe(stage);
function preview(){const w=frame.contentWindow,d=w.document,y=frame.className?0:w.scrollY;d.open();d.write(shown.page);d.close();d.head.append(size);w.scrollTo(0,y);frame.className='';
w.addEventListener('click',e=>{const a=e.target.closest('a[href^="#"]');if(a){e.preventDefault();d.getElementById(a.hash.slice(1)).scrollIntoView()}}); // it has no address of its own to go to
w.addEventListener('keydown',paperkey);w.addEventListener('beforepaste',pastes);w.addEventListener('paste',paste);w.addEventListener('dragover',above);w.addEventListener('dragleave',e=>{if(!e.relatedTarget)over(false)});w.addEventListener('drop',e=>{if(!files(e))return;e.preventDefault();dispatchEvent(new DragEvent('drop',{dataTransfer:e.dataTransfer}))})}
function change(run,now){typed=!now||edits!==made&&typed;run();edits++;store(JSON.stringify(spec));clearTimeout(timer);timer=setTimeout(update,now?0:350)}
async function update(){if(sending)return;sending=true;try{for(;;){const n=edits;let got,no;try{got=await api('paper',{spec})}catch(e){no=e}
while(dragging)await sleep(50);
if(n!==edits)continue;
if(got){made=n;accept(got);break}
wrong(no.message);if(no.status===400){store(good);if(!typed){spec=JSON.parse(good);made=edits;panel()}}break}}finally{sending=false}} // a click that cannot be is taken back, a text stays as it was typed
async function flush(){clearTimeout(timer);while(sending)await sleep(50);if(edits!==made)await update()}

const NAMES={G:'Gibbs energy',H:'Enthalpy',E0:'E + ZPE',E:'Electronic energy'},TYPES={reaction:'Reaction',conformers:'Conformers',isomers:'Isomers',molecules:'Molecules'};
function choice(label,options,value,run,key){return h('label',{},label,h('select',{onchange:e=>change(()=>run(e.target.value),1),'data-key':key},options.map(o=>{const [v,t]=Array.isArray(o)?o:[o,o];return h('option',{value:v,selected:v===value,title:t},t)})))}
function text(label,key,more){return h('label',{},label,h(more||'input',{type:more?null:'text',value:spec[key]||'','data-key':key,oninput:e=>change(()=>{spec[key]=e.target.value})}))}
const TEXTS={Abstract:'abstract',Introduction:'introduction',Methods:'methods',Discussion:'discussion',Conclusion:'conclusion',Acknowledgments:'acknowledgments'};
function panel(){const lines=[h('div',{key:'words'},text('Title','title','textarea'),text('Authors','authors'),text('Affiliation','affiliation')),
h('details',{key:'texts',open:(side.querySelector('details')||{}).open},h('summary',{},'Text',h('span',{},'abstract, introduction, methods …')),h('p',{},'An empty line begins a paragraph. Without an abstract here, one is written from the numbers.'),Object.entries(TEXTS).map(([l,k])=>text(l,k,'textarea'))),
shown.sets.map(set),shown.tables.map(figure)];
const checks=[...shown.sets,...shown.tables].flatMap(g=>g.checks);if(checks.length)lines.push(h('section',{key:'check'},h('h2',{},'To check',h('span',{},checks.length)),h('ul.notes',{},checks.map(c=>h('li',{},c)))));
const out=spec.sets.flatMap(s=>s.states.filter(x=>x.unused&&!s.states.some(y=>y.unused&&needs(y,x))).map(x=>[s,x])),left=shown.left,off=(spec.tables||[]).filter(t=>t.unused),idle=shown.idle; // what was left out stays in the input, with a mark
if(left.length||out.length||off.length||idle.length)lines.push(h('section',{key:'left'},h('h2',{},'Not used',h('span',{},left.length+out.length+off.length+idle.length)),h('ul',{},
out.map(([s,x])=>h('li.item',{key:spec.sets.indexOf(s)+' '+x.label},h('b',{},(spec.sets.length>1&&s.name?s.name+', ':'')+x.label),h('button',{type:'button',onclick:()=>change(()=>{for(const y of s.states)if(y===x||needs(x,y))delete y.unused},1)},'Put back'),'left out by hand')),
off.map(t=>h('li.item',{key:'figure '+spec.tables.indexOf(t)},h('b',{},t.name),h('button',{type:'button',onclick:()=>change(()=>delete t.unused,1)},'Put back'),'left out by hand')),
idle.map(f=>h('li.item',{key:'table '+f},h('b',{},f),h('button',{type:'button',onclick:()=>change(()=>(spec.files=spec.files||[]).push(f),1)},'Add'),'a table')),
left.map(l=>h('li.item',{key:'file '+l.file},h('b',{},l.file,l.line>0&&h('wbr'),l.line>0&&':'+l.line),h('span',{}),l.why)))));
renew(side,lines.flat())}
side.addEventListener('focusout',()=>setTimeout(()=>{if(shown&&edits===made&&!dragging)panel()})); // a field that is left says what the paper says
const needs=(sum,x)=>(sum.sum||[]).includes(x.label);
function set(g){const i=g.at,s=spec.sets[i],find=l=>s.states.find(x=>x.label===l&&!x.unused),rows=g.states.map(x=>({...x,key:x.label,entry:find(x.label),partsof:x.parts.map(find),more:x.share&&x.share+' %'}));
const order=()=>{const parts=s.states.filter(x=>s.states.some(y=>needs(y,x))),all=s.states.filter(x=>!parts.includes(x)),out=rows.map(r=>r.entry); // the molecules of the sums, and the rows
all.forEach((x,k)=>{if(!out.includes(x))out.splice(k?out.indexOf(all[k-1])+1:0,0,x)});s.states=[...parts,...out];delete s['//order as found']}; // a row that is not shown stays after the one it follows
const leave=r=>()=>{r.entry.unused=true;for(const x of r.partsof)if(!s.states.some(y=>!y.unused&&needs(y,x)))x.unused=true}; // a molecule may be needed elsewhere
const box=h('div.rows',{},rows.map(r=>row(rows,r,order,to=>{if(s.reference===r.entry.label)s.reference=to;r.entry.label=to},(rows.length>1||shown.sets.length+shown.tables.length>1)&&leave(r))));
const ref=g.reference&&choice('Relative to',g.states.map(x=>x.label),g.reference,v=>s.reference=rows.find(r=>r.label===v).entry.label,'ref'+i); // which may have another name by now
return h('section',{key:'set '+i},h('div.head',{},shown.sets.length>1?h('input.bare',{type:'text',value:s.name,'data-key':'set'+i,'aria-label':'Name of the set',oninput:e=>change(()=>{s.name=e.target.value})}):h('h2',{},g.type==='molecules'||g.type==='single'?'Molecules':'States'),
g.states.length>1&&h('select',{'aria-label':'Kind of set',onchange:e=>change(()=>{s.type=e.target.value;delete s.reference},1)},Object.entries(TYPES).map(([v,t])=>h('option',{value:v,selected:v===g.type},t)))),box,
h('div.pair',{},g.energies.length>1&&choice('Energy',g.energies.map(a=>[a,NAMES[a]]).reverse(),g.energy,v=>s.energy=v,'energy'+i),ref&&choice('Unit',F.units,g.unit,v=>s.unit=v,'unit'+i)),
h('div.pair',{},ref,g.levels.length>1&&choice('Level of theory',g.levels,g.chosen,v=>s.level=v,'level'+i)),
g.temperatures.length>1&&(g.energy==='G'||g.energy==='H'||g.type==='conformers')&&h('div.pair',{},choice('Temperature',g.temperatures.map(t=>[String(t),t+' K']),String(g.temperature),v=>s.temperature=Number(v),'temperature'+i)),
g.energy==='G'&&g.frequencies&&h('label.check',{},h('input',{type:'checkbox',checked:g.quasi_harmonic,onchange:e=>change(()=>s.quasi_harmonic=e.target.checked,1)}),'Quasi-harmonic entropies'),
g.energy==='G'&&g.frequencies&&g.type==='reaction'&&h('label.check',{},h('input',{type:'checkbox',checked:g.standard_state==='1 M',onchange:e=>change(()=>s.standard_state=e.target.checked?'1 M':'1 atm',1)}),'Standard state 1 M'))}
// a figure from a table: what is drawn against what
const KINDS={line:'Curve',points:'Points',map:'Map',bars:'Values',none:'Table'};
function figure(t){const i=t.at,s=spec.tables[i],cols=t.columns,of=ref=>cols.find(c=>c.ref===ref)||{},map=t.kind==='map',against=map||t.kind==='line'||t.kind==='points',field=t.several?'file':'y';
const rows=t.curves.map((c,k)=>({...c,key:t.several?'file '+c.files[0]:'column '+c.ref,entry:s[field][k],more:c.error&&'± '+of(c.error).title}));
const order=()=>{s[field]=rows.map(r=>r.entry);if(!t.several)s.error=rows.map(r=>r.error)};
const input=(label,key,value,run)=>h('label',{},label,h('input',{type:'text',value,'data-key':key+i,spellcheck:false,oninput:e=>change(()=>run(e.target.value.trim()))}));
const against_=c=>change(()=>{const r=rows.find(r=>r.ref===c.ref),old=of(t.x);s.x=c.ref;delete s.plot; // the program finds the kind of figure that suits it
if(r&&!t.several){if(old.numbers)Object.assign(r,{entry:old.ref,error:old.error});else if(rows.length>1)rows.splice(rows.indexOf(r),1);order()}},1);
const kind=to=>change(()=>{if(to==='map'){s.x=t.map;if(!t.several){const free=c=>!t.map.includes(c.ref); // the axes are no curves
let on=rows.filter(free);if(!on.length)on=cols.filter(c=>c.numbers&&free(c)&&!cols.some(o=>o.error===c.ref)).slice(0,1).map(c=>({entry:c.ref,error:c.error}));rows.splice(0,rows.length,...on);order()}}else if(map)s.x=s.x[0];s.plot=to},1);
const side_=(label,k)=>h('div.pair',{},h('label',{},label,h('select',{'data-key':(k?'over':'x')+i,onchange:()=>change(()=>s.x=[...s.x].reverse(),1)},t.map.map(r=>h('option',{selected:r===t.map[k],title:of(r).title},of(r).title)))),
input('Its name',k?'overname':'xname',k?t.overname:t.xname,to=>s.x=s.x.map((x,n)=>n!==k?x:to&&to!==of(t.map[k]).title?{[to]:t.map[k]}:t.map[k])));
const more=t.several?[]:cols.filter(c=>c.numbers&&c.ref!==t.x&&c.ref!==t.over&&!rows.some(r=>r.ref===c.ref)),others=against?shown.idle:[];
const add=v=>change(()=>{const c=more[v];if(c){rows.push({entry:c.ref,error:c.error});order()}else s.file=[s.file,others[v-more.length]].flat()},1);
return h('section',{key:'figure '+i},h('div.head',{},h('input.bare',{type:'text',value:t.name,'data-key':'figure'+i,'aria-label':'Name of the figure',oninput:e=>{const to=e.target.value.trim();if(to)change(()=>s.name=to)}}),
h('select',{'aria-label':'Kind of figure','data-key':'kind'+i,onchange:e=>kind(e.target.value)},Object.entries(KINDS).filter(([k])=>k==='map'?t.map.length:of(t.x).numbers?!t.several||k==='line'||k==='points':k==='bars'||k==='none').map(([v,l])=>h('option',{value:v,selected:v===t.kind},l))),
(shown.tables.length>1||shown.sets.length>0)&&h('button',{type:'button',title:'Leave out','aria-label':'Leave out '+t.name,onclick:()=>change(()=>s.unused=true,1)},icon('x'))),
h('div.rows',{},rows.map((r,k)=>row(rows,r,order,to=>{r.entry={[to]:t.several?Object.values(r.entry)[0]:r.ref};order()},rows.length>1&&(()=>{rows.splice(k,1);order()})))),
map?[side_('Horizontal axis',0),side_('Vertical axis',1)]:h('div.pair',{},h('label',{},against?'Horizontal axis':'Names from',h('select',{'data-key':'x'+i,onchange:e=>against_(cols[e.target.value])},cols.map((c,k)=>(c.numbers||!t.several)&&h('option',{value:String(k),selected:c.ref===t.x,title:c.title},c.title)))),
input('Its name','xname',t.xname,to=>s.x=to&&to!==of(t.x).title?{[to]:t.x}:t.x)),
(t.axis!=null||more.length+others.length>0)&&h('div.pair',{},more.length+others.length>0&&h('label',{},map?'Add a map':against?'Add a curve':'Add a column',h('select',{'data-key':'add'+i,onchange:e=>add(+e.target.value)},h('option',{value:'',selected:true},'Choose'),
[...more.map(c=>c.title),...others].map((l,k)=>h('option',{value:String(k),title:l},l)))),
t.axis!=null&&input(map?'Colour scale':'Vertical axis','axis',t.axis,to=>{if(to)s.axis=to;else delete s.axis})))}
// a line with a name that can be changed, moved and left out
function row(rows,r,order,rename,leave){const name=h('input.bare',{type:'text',value:r.label,'aria-label':'Name',title:r.files.join('\n'),spellcheck:false,
oninput:e=>{const to=e.target.value.trim();if(!to)return;if(r.key===r.label)e.currentTarget.parentNode.key=to;change(()=>rename(to))},
onkeydown:e=>{const d=e.altKey&&{ArrowUp:-1,ArrowDown:1}[e.key],at=rows.indexOf(r),mine=e.currentTarget.parentNode,other=d&&(d<0?mine.previousSibling:mine.nextSibling);
if(other){e.preventDefault();rows[at]=rows[at+d];rows[at+d]=r;mine[d<0?'after':'before'](other);change(order,1)}else if(e.keyCode===13)e.currentTarget.blur()}}); // 229: an Enter that only ends a composed word
return h('div.row',{key:r.key},h('span.grip',{title:'Drag to reorder (Alt+Up, Alt+Down)',onpointerdown:p=>drag(p,p.currentTarget.parentNode,rows,r,order)},icon('grip')),name,h('output',{},r.value),h('output',{hidden:!r.more,title:r.more},r.more),
leave&&h('button',{type:'button',title:'Leave out','aria-label':'Leave out '+r.label,onclick:()=>change(leave,1)},icon('x')))}
function drag(p,e,rows,r,order){p.preventDefault();const box=e.parentNode,sheet=side.scrollHeight>side.clientHeight?side:document.scrollingElement,y0=p.clientY+sheet.scrollTop,hold=()=>p.target.setPointerCapture(p.pointerId);
let at=rows.indexOf(r),moved=0,last=p,seen=sheet.scrollTop;const from=at;e.classList.add('moving');dragging=true;hold();
const move=q=>{last=q;const y=q.clientY+sheet.scrollTop-y0;e.style.transform='translateY('+(y-moved*32)+'px)';const to=Math.max(0,Math.min(rows.length-1,from+Math.round(y/32)));
if(to!==at){rows.splice(at,1);rows.splice(to,0,r);const others=[...box.querySelectorAll('.row')].filter(x=>x!==e);box.insertBefore(e,others[to]||null);hold();at=to;moved=to-from;e.style.transform='translateY('+(y-moved*32)+'px)'}};
const run=setInterval(()=>{const y=last.clientY,way=Math.sign(y-p.clientY),top=$('top').offsetHeight,list=box.getBoundingClientRect(); // at the edge the list runs on, while there is more of it
if(way<0?y<top+32&&list.top<top:y>innerHeight-32&&list.bottom>innerHeight)sheet.scrollTop+=8*way;
if(sheet.scrollTop!==seen){seen=sheet.scrollTop;move(last)}},16);
const end=()=>{dragging=false;clearInterval(run);removeEventListener('pointermove',move);removeEventListener('pointerup',end);removeEventListener('pointercancel',end);e.classList.remove('moving');e.style.transform='';if(at!==from)change(order,1)};
addEventListener('pointermove',move);addEventListener('pointerup',end);addEventListener('pointercancel',end)}

// ---- taking it home
async function drawings(){const out=[];for(const s of frame.contentDocument.querySelectorAll('figure svg'))out.push(await toPng(new XMLSerializer().serializeToString(s),600));return out}
// browsers put an address on the pages, that of the window or that of the paper: for that time it goes without the secret
function printout(){const w=frame.contentWindow,at=location.href,go=(x,to)=>{try{x.history.replaceState(null,'',to)}catch(e){}};go(w,'/');go(window,'/');try{w.print()}finally{go(window,at)}}
async function paperkey(e){if(e.keyCode!==80||!(/Mac/.test(navigator.platform)?e.metaKey:e.ctrlKey)||e.shiftKey||e.altKey||!shown)return; // Ctrl+P is for the paper, not for this window
e.preventDefault();await flush();if(edits===made)printout()}
addEventListener('keydown',paperkey);
async function take(kind){const b=$(kind),label=b.textContent;wrong();b.disabled=true;b.style.width=b.offsetWidth+'px';b.textContent='…';
try{await flush();if(edits!==made)return;
if(kind==='pdf'&&!shown.pdf)return printout();
const blob=await api('export',{kind,n:shown.n,spec,png:kind==='pdf'?[]:await drawings()},1),a=h('a',{href:URL.createObjectURL(blob),download:shown.name+(kind==='zip'?'_paper.zip':'.'+kind)});a.click();setTimeout(()=>URL.revokeObjectURL(a.href),60000)}
catch(e){if(e.print){shown.pdf=false;printout()}else wrong(e.message)}finally{b.disabled=false;b.textContent=label;b.style.width=''}}
for(const k of ['pdf','docx','zip'])$(k).onclick=()=>take(k);
$('again').onclick=async()=>{await flush();const at=shown&&shown.place;first();go(at||F.start.path||'')};
if(F.example){$('example').hidden=false;$('example').onclick=()=>start({spec:{folder:F.example}})}
(async()=>{const s=F.start;if(keep.spec)return start({spec:JSON.parse(keep.spec),options:{}});if(s.spec||s.json)return start(s);go(s.path)})();
</script></body></html>
'''


# ---------------------------------------------------------------- the command line

def report(p):
    """What was found, for the terminal."""
    out = []
    for g in p.sets:
        out.append('%s%s' % (g.name + ': ' if g.name else '', count(len(g.states), g.noun if g.type != 'reaction' else 'state')) +
                   (', %s in %s' % (SYMBOL[g.energy], g.unit) if g.states[0].dE is not None else '') + (' at ' + g.level if g.level else '') +
                   (', %g K' % g.T if g.energy in 'GH' and g.level else ''))
        size = {s.label: sum(1 + is_wide(c) for c in s.label) for s in g.states}
        for s in g.states:
            out.append('  %s%s %s%s' % (s.label, ' ' * (max(size.values()) - size[s.label]), '%9.*f' % (2 if g.unit != 'meV' else 0, s.dE) if s.dE is not None else '%16.6f hartree' % s.value,
                                        '%8s %%' % percent(s.share) if s.share is not None else ''))
    for t in p.tables:
        head, rows = (summary(t, lambda x, text: text) or ('', '', []))[1:3] if t.kind == 'line' or t.over else value_table(t, lambda x, text: text, most=18)[:2]
        some = len(rows) if t.kind == 'line' or t.over else len(filled(t.ys))
        out.append('%s: %s' % (t.name, count(max(len(y.rows) for y in t.ys), 'value')) + (', %s' % count(len(t.ys), 'column' if t.kind in ('bars', 'none') else 'curve') if len(t.ys) > 1 else ''))
        rows = [[unmarked(small(x)) for x in r] for r in [head] + rows]
        wide = [max(text_columns(r[k]) for r in rows) for k in range(len(head))]
        cut_ = 16 if some > 17 else 18                          # with the head
        for r in rows[:cut_]:
            out.append('  ' + '  '.join(x + ' ' * (w - text_columns(x)) if n == 0 or is_text([y[n] for y in rows[1:]]) else ' ' * (w - text_columns(x)) + x for n, (x, w) in enumerate(zip(r, wide))).rstrip())
        out += ['  and %d more rows' % (some + 1 - cut_)] * (some + 1 > cut_)
    checks = to_check(p)
    if checks:
        out += ['', 'To check'] + ['  - ' + c for c in checks]
    if p.left:
        out += ['', 'Not used'] + ['  %s: %s%s' % (place_of(Src(l.file, 0, ''), p), l.why, ' (line %d)' % l.src.line if l.src else '') for l in p.left[:40]]
        out += ['  and %d more, see paper.json' % (len(p.left) - 40)] if len(p.left) > 40 else []
    if p.idle:
        out += ['', 'Tables that were not used: %s. Name them in "files" to see them.' % listed([place_of(Src(f, 0, ''), p) for f in p.idle], 8)]
    return '\n'.join(out)


def text_columns(s):
    """The room a text takes in a terminal."""
    return sum(0 if unicodedata.combining(c) else 1 + is_wide(c) for c in s)


def say(text):
    """A line in the terminal that is replaced by the next one."""
    if sys.stderr.isatty():
        print('\r%-40s\r%s' % ('', text), end='' if text else '\r', file=sys.stderr, flush=True)


def main(argv=None):
    ap = argparse.ArgumentParser(prog='qm2paper', description='Turns a folder of quantum chemistry outputs, or tables of numbers, into a paper.',
                                 epilog='Without arguments the browser interface opens.')
    ap.add_argument('source', nargs='*', help='a folder, a JSON file, output files, tables (CSV or Excel), or - for JSON from a pipe')
    ap.add_argument('-o', '--output', metavar='FOLDER', help='where to write (default: NAME_paper in the current folder)')
    ap.add_argument('--formats', metavar='LIST', help='some of ' + ','.join(FORMATS) + ' (default: all)')
    ap.add_argument('--title')
    ap.add_argument('--authors')
    ap.add_argument('--type', help='reaction, conformers, isomers or molecules (default: worked out from the files)')
    ap.add_argument('--energy', help='G, H, E0 (E + ZPE) or E (default: G if there are frequencies)')
    ap.add_argument('--unit', help='kcal/mol, kJ/mol, eV or meV')
    ap.add_argument('--temperature', type=float, metavar='K')
    ap.add_argument('--level', help='level of the electronic energies, such as "M06-2X/def2-TZVP"')
    ap.add_argument('--reference', metavar='STATE', help='state that is set to zero')
    ap.add_argument('--exclude', action='append', metavar='PATTERN', help='files to leave out; may be given more than once')
    ap.add_argument('--quasi-harmonic', action='store_true', default=None, help='quasi-harmonic entropies after Grimme')
    ap.add_argument('--plot', help='what a table becomes: line, points, map (a value over two coordinates), bars (a row for every name) or none (the table alone)')
    ap.add_argument('-x', action='append', metavar='COLUMN', help='heading or number of the column on the horizontal axis; twice for a map')
    ap.add_argument('-y', action='append', metavar='COLUMN', help='column to draw against it; may be given more than once')
    ap.add_argument('--gui', action='store_true', help='open the browser interface with this input')
    ap.add_argument('--port', type=int, default=0, help='port of the browser interface')
    ap.add_argument('--version', action='version', version='qm2paper ' + __version__)
    a = ap.parse_args(argv)
    for f in (sys.stdout, sys.stderr):
        if hasattr(f, 'reconfigure'):                           # terminals that cannot show every sign
            f.reconfigure(errors='replace')
    options = {k: getattr(a, k) for k in ('output', 'formats', 'title', 'authors', 'type', 'energy', 'unit', 'temperature', 'level', 'reference', 'exclude', 'quasi_harmonic', 'plot', 'x', 'y')}
    try:
        source = a.source[0] if len(a.source) == 1 else {'files': [os.path.abspath(x) for x in a.source]} if a.source else None
        if source == '-':
            source = read_json(sys.stdin.buffer.read(), 'The input')
        if source is None or a.gui:
            return serve(source, a.port, {k: v for k, v in options.items() if v is not None})
        p = load(source, Reader(say), **options)
        say('Writing')
        p.outputs = write(p, compose(p))
        say('')
    except InputError as e:
        say('')
        print('qm2paper: %s' % e, file=sys.stderr)
        return 2
    except OSError as e:
        say('')
        print('qm2paper: %s: %s' % (e.filename, e.strerror) if e.filename else 'qm2paper: %s' % e, file=sys.stderr)
        return 2
    print(report(p))
    folder = os.path.dirname(p.outputs['json'])
    made = sorted({os.path.relpath(x, folder) for x in p.outputs.values()}, key=lambda x: ('paper.' not in x, x))
    print('\nWritten to %s: %s' % (relative_path(folder, os.getcwd()) if not relative_path(folder, os.getcwd()).startswith('../..') else folder, ', '.join(made)))
    for x in p.notes:
        print('  ' + x)
    return 0


# ---------------------------------------------------------------- references: authors|title|journal|year|volume|pages|DOI, from Crossref

REFS = {
    'b88': 'Becke, A. D.|Density-functional exchange-energy approximation with correct asymptotic behavior|Phys. Rev. A|1988|38|3098–3100|10.1103/PhysRevA.38.3098',
    'b3': 'Becke, A. D.|Density-functional thermochemistry. III. The role of exact exchange|J. Chem. Phys.|1993|98|5648–5652|10.1063/1.464913',
    'bhh': 'Becke, A. D.|A new mixing of Hartree–Fock and local density-functional theories|J. Chem. Phys.|1993|98|1372–1377|10.1063/1.464304',
    'lyp': 'Lee, C.; Yang, W.; Parr, R. G.|Development of the Colle-Salvetti correlation-energy formula into a functional of the electron density|Phys. Rev. B|1988|37|785–789|10.1103/PhysRevB.37.785',
    'stephens': 'Stephens, P. J.; Devlin, F. J.; Chabalowski, C. F.; Frisch, M. J.|Ab Initio Calculation of Vibrational Absorption and Circular Dichroism Spectra Using Density Functional Force Fields|J. Phys. Chem.|1994|98|11623–11627|10.1021/j100096a001',
    'slater': 'Slater, J. C.|A Simplification of the Hartree-Fock Method|Phys. Rev.|1951|81|385–390|10.1103/PhysRev.81.385',
    'vwn': 'Vosko, S. H.; Wilk, L.; Nusair, M.|Accurate spin-dependent electron liquid correlation energies for local spin density calculations: a critical analysis|Can. J. Phys.|1980|58|1200–1211|10.1139/p80-159',
    'p86': 'Perdew, J. P.|Density-functional approximation for the correlation energy of the inhomogeneous electron gas|Phys. Rev. B|1986|33|8822–8824|10.1103/PhysRevB.33.8822',
    'pw91': 'Perdew, J. P.; Wang, Y.|Accurate and simple analytic representation of the electron-gas correlation energy|Phys. Rev. B|1992|45|13244–13249|10.1103/PhysRevB.45.13244',
    'pbe': 'Perdew, J. P.; Burke, K.; Ernzerhof, M.|Generalized Gradient Approximation Made Simple|Phys. Rev. Lett.|1996|77|3865–3868|10.1103/PhysRevLett.77.3865',
    'revpbe': 'Zhang, Y.; Yang, W.|Comment on “Generalized Gradient Approximation Made Simple”|Phys. Rev. Lett.|1998|80|890|10.1103/PhysRevLett.80.890',
    'pbe0': 'Adamo, C.; Barone, V.|Toward reliable density functional methods without adjustable parameters: The PBE0 model|J. Chem. Phys.|1999|110|6158–6170|10.1063/1.478522',
    'tpss': 'Tao, J.; Perdew, J. P.; Staroverov, V. N.; Scuseria, G. E.|Climbing the Density Functional Ladder: Nonempirical Meta–Generalized Gradient Approximation Designed for Molecules and Solids|Phys. Rev. Lett.|2003|91|146401|10.1103/PhysRevLett.91.146401',
    'tpssh': 'Staroverov, V. N.; Scuseria, G. E.; Tao, J.; Perdew, J. P.|Comparative assessment of a new nonempirical density functional: Molecules and hydrogen-bonded complexes|J. Chem. Phys.|2003|119|12129–12137|10.1063/1.1626543',
    'r2scan': 'Furness, J. W.; Kaplan, A. D.; Ning, J.; Perdew, J. P.; Sun, J.|Accurate and Numerically Efficient r²SCAN Meta-Generalized Gradient Approximation|J. Phys. Chem. Lett.|2020|11|8208–8215|10.1021/acs.jpclett.0c02405',
    'r2scan3c': 'Grimme, S.; Hansen, A.; Ehlert, S.; Mewes, J.-M.|r²SCAN-3c: A “Swiss army knife” composite electronic-structure method|J. Chem. Phys.|2021|154|064103|10.1063/5.0040021',
    'b973c': 'Brandenburg, J. G.; Bannwarth, C.; Hansen, A.; Grimme, S.|B97-3c: A revised low-cost variant of the B97-D density functional method|J. Chem. Phys.|2018|148|064104|10.1063/1.5012601',
    'pbeh3c': 'Grimme, S.; Brandenburg, J. G.; Bannwarth, C.; Hansen, A.|Consistent structures and interactions by density functional theory with small atomic orbital basis sets|J. Chem. Phys.|2015|143|054107|10.1063/1.4927476',
    'hf3c': 'Sure, R.; Grimme, S.|Corrected small basis set Hartree-Fock method for large systems|J. Comput. Chem.|2013|34|1672–1685|10.1002/jcc.23317',
    'wb97x3c': 'Müller, M.; Hansen, A.; Grimme, S.|ωB97X-3c: A composite range-separated hybrid DFT method with a molecule-optimized polarized valence double-ζ basis set|J. Chem. Phys.|2023|158|014103|10.1063/5.0133026',
    'm06l': 'Zhao, Y.; Truhlar, D. G.|A new local density functional for main-group thermochemistry, transition metal bonding, thermochemical kinetics, and noncovalent interactions|J. Chem. Phys.|2006|125|194101|10.1063/1.2370993',
    'm06': 'Zhao, Y.; Truhlar, D. G.|The M06 suite of density functionals for main group thermochemistry, thermochemical kinetics, noncovalent interactions, excited states, and transition elements: two new functionals and systematic testing of four M06-class functionals and 12 other functionals|Theor. Chem. Acc.|2008|120|215–241|10.1007/s00214-007-0310-x',
    'm052x': 'Zhao, Y.; Schultz, N. E.; Truhlar, D. G.|Design of Density Functionals by Combining the Method of Constraint Satisfaction with Parametrization for Thermochemistry, Thermochemical Kinetics, and Noncovalent Interactions|J. Chem. Theory Comput.|2006|2|364–382|10.1021/ct0502763',
    'mn15': 'Yu, H. S.; He, X.; Li, S. L.; Truhlar, D. G.|MN15: A Kohn–Sham global-hybrid exchange–correlation density functional with broad accuracy for multi-reference and single-reference systems and noncovalent interactions|Chem. Sci.|2016|7|5032–5051|10.1039/C6SC00705H',
    'mn15l': 'Yu, H. S.; He, X.; Truhlar, D. G.|MN15-L: A New Local Exchange-Correlation Functional for Kohn–Sham Density Functional Theory with Broad Accuracy for Atoms, Molecules, and Solids|J. Chem. Theory Comput.|2016|12|1280–1293|10.1021/acs.jctc.5b01082',
    'b97d': 'Grimme, S.|Semiempirical GGA-type density functional constructed with a long-range dispersion correction|J. Comput. Chem.|2006|27|1787–1799|10.1002/jcc.20495',
    'hse': 'Heyd, J.; Scuseria, G. E.; Ernzerhof, M.|Hybrid functionals based on a screened Coulomb potential|J. Chem. Phys.|2003|118|8207–8215|10.1063/1.1564060',
    'hse06': 'Krukau, A. V.; Vydrov, O. A.; Izmaylov, A. F.; Scuseria, G. E.|Influence of the exchange screening parameter on the performance of screened hybrid functionals|J. Chem. Phys.|2006|125|224106|10.1063/1.2404663',
    'pw6b95': 'Zhao, Y.; Truhlar, D. G.|Design of Density Functionals That Are Broadly Accurate for Thermochemistry, Thermochemical Kinetics, and Nonbonded Interactions|J. Phys. Chem. A|2005|109|5656–5667|10.1021/jp050536c',
    'cam': 'Yanai, T.; Tew, D. P.; Handy, N. C.|A new hybrid exchange–correlation functional using the Coulomb-attenuating method (CAM-B3LYP)|Chem. Phys. Lett.|2004|393|51–57|10.1016/j.cplett.2004.06.011',
    'lcwpbe': 'Vydrov, O. A.; Scuseria, G. E.|Assessment of a long-range corrected hybrid functional|J. Chem. Phys.|2006|125|234109|10.1063/1.2409292',
    'apfd': 'Austin, A.; Petersson, G. A.; Frisch, M. J.; Dobek, F. J.; Scalmani, G.; Throssell, K.|A Density Functional with Spherical Atom Dispersion Terms|J. Chem. Theory Comput.|2012|8|4989–5007|10.1021/ct300778e',
    'wb97x': 'Chai, J.-D.; Head-Gordon, M.|Systematic optimization of long-range corrected hybrid density functionals|J. Chem. Phys.|2008|128|084106|10.1063/1.2834918',
    'wb97xd': 'Chai, J.-D.; Head-Gordon, M.|Long-range corrected hybrid density functionals with damped atom–atom dispersion corrections|Phys. Chem. Chem. Phys.|2008|10|6615–6620|10.1039/b810189b',
    'wb97xd3': 'Lin, Y.-S.; Li, G.-D.; Mao, S.-P.; Chai, J.-D.|Long-Range Corrected Hybrid Density Functionals with Improved Dispersion Corrections|J. Chem. Theory Comput.|2013|9|263–272|10.1021/ct300715s',
    'wb97xv': 'Mardirossian, N.; Head-Gordon, M.|ωB97X-V: A 10-parameter, range-separated hybrid, generalized gradient approximation density functional with nonlocal correlation, designed by a survival-of-the-fittest strategy|Phys. Chem. Chem. Phys.|2014|16|9904–9924|10.1039/c3cp54374a',
    'wb97d3bj': 'Najibi, A.; Goerigk, L.|The Nonlocal Kernel in van der Waals Density Functionals as an Additive Correction: An Extensive Analysis with Special Emphasis on the B97M-V and ωB97M-V Approaches|J. Chem. Theory Comput.|2018|14|5725–5738|10.1021/acs.jctc.8b00842',
    'wb97d4': 'Najibi, A.; Goerigk, L.|DFT-D4 counterparts of leading meta-generalized-gradient approximation and hybrid density functionals for energetics and geometries|J. Comput. Chem.|2020|41|2562–2572|10.1002/jcc.26411',
    'wb97mv': 'Mardirossian, N.; Head-Gordon, M.|ωB97M-V: A combinatorially optimized, range-separated hybrid, meta-GGA density functional with VV10 nonlocal correlation|J. Chem. Phys.|2016|144|214110|10.1063/1.4952647',
    'b2plyp': 'Grimme, S.|Semiempirical hybrid density functional with perturbative second-order correlation|J. Chem. Phys.|2006|124|034108|10.1063/1.2148954',
    'pwpb95': 'Goerigk, L.; Grimme, S.|Efficient and Accurate Double-Hybrid-Meta-GGA Density Functionals—Evaluation with the Extended GMTKN30 Database for General Main Group Thermochemistry, Kinetics, and Noncovalent Interactions|J. Chem. Theory Comput.|2011|7|291–309|10.1021/ct100466k',
    'b97mv': 'Mardirossian, N.; Head-Gordon, M.|Mapping the genome of meta-generalized gradient approximation density functionals: The search for B97M-V|J. Chem. Phys.|2015|142|074111|10.1063/1.4907719',
    'lcblyp': 'Iikura, H.; Tsuneda, T.; Yanai, T.; Hirao, K.|A long-range correction scheme for generalized-gradient-approximation exchange functionals|J. Chem. Phys.|2001|115|3540–3544|10.1063/1.1383587',
    'pw91x': 'Perdew, J. P.; Chevary, J. A.; Vosko, S. H.; Jackson, K. A.; Pederson, M. R.; Singh, D. J.; Fiolhais, C.|Atoms, molecules, solids, and surfaces: Applications of the generalized gradient approximation for exchange and correlation|Phys. Rev. B|1992|46|6671–6687|10.1103/PhysRevB.46.6671',
    'rpbe': 'Hammer, B.; Hansen, L. B.; Nørskov, J. K.|Improved adsorption energetics within density-functional theory using revised Perdew-Burke-Ernzerhof functionals|Phys. Rev. B|1999|59|7413–7421|10.1103/PhysRevB.59.7413',
    'optx': 'Handy, N. C.; Cohen, A. J.|Left-right correlation energy|Mol. Phys.|2001|99|403–412|10.1080/00268970010018431',
    'o3lyp': 'Cohen, A. J.; Handy, N. C.|Dynamic correlation|Mol. Phys.|2001|99|607–615|10.1080/00268970010023435',
    'x3lyp': 'Xu, X.; Goddard, W. A., III.|The X3LYP extended density functional for accurate descriptions of nonbond interactions, spin states, and thermochemical properties|Proc. Natl. Acad. Sci. U.S.A.|2004|101|2673–2677|10.1073/pnas.0308730100',
    'mpw': 'Adamo, C.; Barone, V.|Exchange functionals with improved long-range behavior and adiabatic connection methods without adjustable parameters: The mPW and mPW1PW models|J. Chem. Phys.|1998|108|664–675|10.1063/1.475428',
    'm05': 'Zhao, Y.; Schultz, N. E.; Truhlar, D. G.|Exchange-correlation functional with broad accuracy for metallic and nonmetallic compounds, kinetics, and noncovalent interactions|J. Chem. Phys.|2005|123|161103|10.1063/1.2126975',
    'm06hf': 'Zhao, Y.; Truhlar, D. G.|Density Functional for Spectroscopy: No Long-Range Self-Interaction Error, Good Performance for Rydberg and Charge-Transfer States, and Better Performance on Average than B3LYP for Ground States|J. Phys. Chem. A|2006|110|13126–13130|10.1021/jp066479k',
    'm08hx': 'Zhao, Y.; Truhlar, D. G.|Exploring the Limit of Accuracy of the Global Hybrid Meta Density Functional for Main-Group Thermochemistry, Kinetics, and Noncovalent Interactions|J. Chem. Theory Comput.|2008|4|1849–1868|10.1021/ct800246v',
    'm11': 'Peverati, R.; Truhlar, D. G.|Improving the Accuracy of Hybrid Meta-GGA Density Functionals by Range Separation|J. Phys. Chem. Lett.|2011|2|2810–2817|10.1021/jz201170d',
    'm11l': 'Peverati, R.; Truhlar, D. G.|M11-L: A Local Density Functional That Provides Improved Accuracy for Electronic Structure Calculations in Chemistry and Physics|J. Phys. Chem. Lett.|2012|3|117–124|10.1021/jz201525m',
    'mn12l': 'Peverati, R.; Truhlar, D. G.|An improved and broadly accurate local approximation to the exchange–correlation density functional: The MN12-L functional for electronic structure calculations in chemistry and physics|Phys. Chem. Chem. Phys.|2012|14|13171|10.1039/c2cp42025b',
    'b98': 'Schmider, H. L.; Becke, A. D.|Optimized density functionals from the extended G2 test set|J. Chem. Phys.|1998|108|9624–9631|10.1063/1.476438',
    'b972': 'Wilson, P. J.; Bradley, T. J.; Tozer, D. J.|Hybrid exchange-correlation functional determined from thermochemical data and ab initio potentials|J. Chem. Phys.|2001|115|9233–9242|10.1063/1.1412605',
    'bmk': 'Boese, A. D.; Martin, J. M. L.|Development of density functionals for thermochemical kinetics|J. Chem. Phys.|2004|121|3405–3416|10.1063/1.1774975',
    'tpss0': 'Grimme, S.|Accurate Calculation of the Heats of Formation for Large Main Group Compounds with Spin-Component Scaled MP2 Methods|J. Phys. Chem. A|2005|109|3067–3077|10.1021/jp050036j',
    'b2plypd': 'Schwabe, T.; Grimme, S.|Double-hybrid density functionals with long-range dispersion corrections: higher accuracy and extended applicability|Phys. Chem. Chem. Phys.|2007|9|3397|10.1039/b704725h',
    'mpw2plyp': 'Schwabe, T.; Grimme, S.|Towards chemical accuracy for the thermodynamics of large molecules: new hybrid density functionals including non-local correlation effects|Phys. Chem. Chem. Phys.|2006|8|4398|10.1039/b608478h',
    'b2gpplyp': 'Karton, A.; Tarnopolsky, A.; Lamère, J.-F.; Schatz, G. C.; Martin, J. M. L.|Highly Accurate First-Principles Benchmark Data Sets for the Parametrization and Validation of Density Functional and Other Approximate Methods. Derivation of a Robust, Generally Applicable, Double-Hybrid Functional for Thermochemistry and Thermochemical Kinetics|J. Phys. Chem. A|2008|112|12868–12886|10.1021/jp801805p',
    'dsdblyp': 'Kozuch, S.; Gruzman, D.; Martin, J. M. L.|DSD-BLYP: A General Purpose Double Hybrid Density Functional Including Spin Component Scaling and Dispersion Correction|J. Phys. Chem. C|2010|114|20801–20808|10.1021/jp1070852',
    'dsdpbep86': 'Kozuch, S.; Martin, J. M. L.|DSD-PBEP86: in search of the best double-hybrid DFT with spin-component scaled MP2 and dispersion corrections|Phys. Chem. Chem. Phys.|2011|13|20104|10.1039/c1cp22592h',
    'pbe0dh': 'Brémond, E.; Adamo, C.|Seeking for parameter-free double-hybrid functionals: The PBE0-DH model|J. Chem. Phys.|2011|135|024106|10.1063/1.3604569',
    'pbeqidh': 'Brémond, É.; Sancho-García, J. C.; Pérez-Jiménez, Á. J.; Adamo, C.|Communication: Double-hybrid functionals from adiabatic-connection: The QIDH model|J. Chem. Phys.|2014|141|031101|10.1063/1.4890314',
    'revdsd': 'Santra, G.; Sylvetsky, N.; Martin, J. M. L.|Minimally Empirical Double-Hybrid Functionals Trained against the GMTKN55 Database: revDSD-PBEP86-D4, revDOD-PBE-D4, and DOD-SCAN-D4|J. Phys. Chem. A|2019|123|5129–5143|10.1021/acs.jpca.9b03157',
    'wb2plyp': 'Casanova-Páez, M.; Dardis, M. B.; Goerigk, L.|ωB2PLYP and ωB2GPPLYP: The First Two Double-Hybrid Density Functionals with Long-Range Correction Optimized for Excitation Energies|J. Chem. Theory Comput.|2019|15|4735–4744|10.1021/acs.jctc.9b00013',
    'f12': 'Hättig, C.; Klopper, W.; Köhn, A.; Tew, D. P.|Explicitly Correlated Electrons in Molecules|Chem. Rev.|2012|112|4–74|10.1021/cr200168z',
    'dlpnof12': 'Pavošević, F.; Peng, C.; Pinski, P.; Riplinger, C.; Neese, F.; Valeev, E. F.|SparseMaps—A systematic infrastructure for reduced scaling electronic structure methods. V. Linear scaling explicitly correlated coupled-cluster method with pair natural orbitals|J. Chem. Phys.|2017|146|174108|10.1063/1.4979993',
    'dlpnot1': 'Guo, Y.; Riplinger, C.; Becker, U.; Liakos, D. G.; Minenkov, Y.; Cavallo, L.; Neese, F.|Communication: An improved linear scaling perturbative triples correction for the domain based local pair-natural orbital based singles and doubles coupled cluster method [DLPNO-CCSD(T)]|J. Chem. Phys.|2018|148|011101|10.1063/1.5011798',
    'nevpt2': 'Angeli, C.; Cimiraglia, R.; Evangelisti, S.; Leininger, T.; Malrieu, J. P.|Introduction of n-electron valence states for multireference perturbation theory|J. Chem. Phys.|2001|114|10252–10264|10.1063/1.1361246',
    'casscf': 'Roos, B. O.; Taylor, P. R.; Siegbahn, P. E. M.|A complete active space SCF method (CASSCF) using a density matrix formulated super-CI approach|Chem. Phys.|1980|48|157–173|10.1016/0301-0104(80)80045-0',
    'oomp2': 'Neese, F.; Schwabe, T.; Kossmann, S.; Schirmer, B.; Grimme, S.|Assessment of Orbital-Optimized, Spin-Component Scaled Second-Order Many-Body Perturbation Theory for Thermochemistry and Kinetics|J. Chem. Theory Comput.|2009|5|3060–3073|10.1021/ct9003299',
    'mp4': 'Krishnan, R.; Frisch, M. J.; Pople, J. A.|Contribution of triple substitutions to the electron correlation energy in fourth order perturbation theory|J. Chem. Phys.|1980|72|4244–4245|10.1063/1.439657',
    'mp3': 'Pople, J. A.; Binkley, J. S.; Seeger, R.|Theoretical models incorporating electron correlation|Int. J. Quantum Chem.|1976|10|1–19|10.1002/qua.560100802',
    'oniom': 'Dapprich, S.; Komáromi, I.; Byun, K. S.; Morokuma, K.; Frisch, M. J.|A new ONIOM implementation in Gaussian98. Part I. The calculation of energies, gradients, vibrational frequencies and electric field derivatives|J. Mol. Struct.: THEOCHEM|1999|461–462|1–21|10.1016/S0166-1280(98)00475-8',
    'bsse': 'Boys, S. F.; Bernardi, F.|The calculation of small molecular interactions by the differences of separate total energies. Some procedures with reduced errors|Mol. Phys.|1970|19|553–566|10.1080/00268977000101561',
    'lcwhpbe': 'Henderson, T. M.; Izmaylov, A. F.; Scalmani, G.; Scuseria, G. E.|Can short-range hybrids describe long-range-dependent properties?|J. Chem. Phys.|2009|131|044108|10.1063/1.3185673',
    'r2scan0': 'Bursch, M.; Neugebauer, H.; Ehlert, S.; Grimme, S.|Dispersion corrected r²SCAN based global hybrid functionals: r²SCANh, r²SCAN0, and r²SCAN50|J. Chem. Phys.|2022|156|134105|10.1063/5.0086040',
    'scan': 'Sun, J.; Ruzsinszky, A.; Perdew, J. P.|Strongly Constrained and Appropriately Normed Semilocal Density Functional|Phys. Rev. Lett.|2015|115|036402|10.1103/PhysRevLett.115.036402',
    'g3mp2': 'Curtiss, L. A.; Redfern, P. C.; Raghavachari, K.; Rassolov, V.; Pople, J. A.|Gaussian-3 theory using reduced Møller–Plesset order|J. Chem. Phys.|1999|110|4703–4709|10.1063/1.478385',
    'g3b3': 'Baboul, A. G.; Curtiss, L. A.; Redfern, P. C.; Raghavachari, K.|Gaussian-3 theory using density functional geometries and zero-point energies|J. Chem. Phys.|1999|110|7650–7657|10.1063/1.478676',
    'cbsapno': 'Ochterski, J. W.; Petersson, G. A.; Montgomery, J. A., Jr.|A complete basis set model chemistry. V. Extensions to six or more heavy atoms|J. Chem. Phys.|1996|104|2598–2619|10.1063/1.470985',
    'mp2': 'Møller, C.; Plesset, M. S.|Note on an Approximation Treatment for Many-Electron Systems|Phys. Rev.|1934|46|618–622|10.1103/PhysRev.46.618',
    'scsmp2': 'Grimme, S.|Improved second-order Møller–Plesset perturbation theory by separate scaling of parallel- and antiparallel-spin pair correlation energies|J. Chem. Phys.|2003|118|9095–9102|10.1063/1.1569242',
    'ccsd': 'Purvis, G. D., III; Bartlett, R. J.|A full coupled-cluster singles and doubles model: The inclusion of disconnected triples|J. Chem. Phys.|1982|76|1910–1918|10.1063/1.443164',
    'ccsdt': 'Raghavachari, K.; Trucks, G. W.; Pople, J. A.; Head-Gordon, M.|A fifth-order perturbation comparison of electron correlation theories|Chem. Phys. Lett.|1989|157|479–483|10.1016/S0009-2614(89)87395-6',
    'dlpno': 'Riplinger, C.; Neese, F.|An efficient and near linear scaling pair natural orbital based local coupled cluster method|J. Chem. Phys.|2013|138|034106|10.1063/1.4773581',
    'dlpnot': 'Riplinger, C.; Sandhoefer, B.; Hansen, A.; Neese, F.|Natural triple excitations in local coupled cluster calculations with pair natural orbitals|J. Chem. Phys.|2013|139|134101|10.1063/1.4821834',
    'qcisd': 'Pople, J. A.; Head-Gordon, M.; Raghavachari, K.|Quadratic configuration interaction. A general technique for determining electron correlation energies|J. Chem. Phys.|1987|87|5968–5975|10.1063/1.453520',
    'cbsqb3': 'Montgomery, J. A., Jr.; Frisch, M. J.; Ochterski, J. W.; Petersson, G. A.|A complete basis set model chemistry. VI. Use of density functional geometries and frequencies|J. Chem. Phys.|1999|110|2822–2827|10.1063/1.477924',
    'cbsqb3b': 'Montgomery, J. A., Jr.; Frisch, M. J.; Ochterski, J. W.; Petersson, G. A.|A complete basis set model chemistry. VII. Use of the minimum population localization method|J. Chem. Phys.|2000|112|6532–6542|10.1063/1.481224',
    'g3': 'Curtiss, L. A.; Raghavachari, K.; Redfern, P. C.; Rassolov, V.; Pople, J. A.|Gaussian-3 (G3) theory for molecules containing first and second-row atoms|J. Chem. Phys.|1998|109|7764–7776|10.1063/1.477422',
    'g4': 'Curtiss, L. A.; Redfern, P. C.; Raghavachari, K.|Gaussian-4 theory|J. Chem. Phys.|2007|126|084108|10.1063/1.2436888',
    'g4mp2': 'Curtiss, L. A.; Redfern, P. C.; Raghavachari, K.|Gaussian-4 theory using reduced order perturbation theory|J. Chem. Phys.|2007|127|124105|10.1063/1.2770701',
    'am1': 'Dewar, M. J. S.; Zoebisch, E. G.; Healy, E. F.; Stewart, J. J. P.|Development and use of quantum mechanical molecular models. 76. AM1: a new general purpose quantum mechanical molecular model|J. Am. Chem. Soc.|1985|107|3902–3909|10.1021/ja00299a024',
    'pm3': 'Stewart, J. J. P.|Optimization of parameters for semiempirical methods I. Method|J. Comput. Chem.|1989|10|209–220|10.1002/jcc.540100208',
    'pm6': 'Stewart, J. J. P.|Optimization of parameters for semiempirical methods V: Modification of NDDO approximations and application to 70 elements|J. Mol. Model.|2007|13|1173–1213|10.1007/s00894-007-0233-4',
    'pm7': 'Stewart, J. J. P.|Optimization of parameters for semiempirical methods VI: more modifications to the NDDO approximations and re-optimization of parameters|J. Mol. Model.|2013|19|1–32|10.1007/s00894-012-1667-x',
    'gfn1': 'Grimme, S.; Bannwarth, C.; Shushkov, P.|A Robust and Accurate Tight-Binding Quantum Chemical Method for Structures, Vibrational Frequencies, and Noncovalent Interactions of Large Molecular Systems Parametrized for All spd-Block Elements (Z = 1–86)|J. Chem. Theory Comput.|2017|13|1989–2009|10.1021/acs.jctc.7b00118',
    'gfn2': 'Bannwarth, C.; Ehlert, S.; Grimme, S.|GFN2-xTB—An Accurate and Broadly Parametrized Self-Consistent Tight-Binding Quantum Chemical Method with Multipole Electrostatics and Density-Dependent Dispersion Contributions|J. Chem. Theory Comput.|2019|15|1652–1671|10.1021/acs.jctc.8b01176',
    'gfnff': 'Spicher, S.; Grimme, S.|Robust Atomistic Modeling of Materials, Organometallic, and Biochemical Systems|Angew. Chem., Int. Ed.|2020|59|15665–15673|10.1002/anie.202004239',
    'xtb': 'Bannwarth, C.; Caldeweyher, E.; Ehlert, S.; Hansen, A.; Pracht, P.; Seibert, J.; Spicher, S.; Grimme, S.|Extended tight-binding quantum chemistry methods|WIREs Comput. Mol. Sci.|2021|11|e1493|10.1002/wcms.1493',
    'd3': 'Grimme, S.; Antony, J.; Ehrlich, S.; Krieg, H.|A consistent and accurate ab initio parametrization of density functional dispersion correction (DFT-D) for the 94 elements H-Pu|J. Chem. Phys.|2010|132|154104|10.1063/1.3382344',
    'd3bj': 'Grimme, S.; Ehrlich, S.; Goerigk, L.|Effect of the damping function in dispersion corrected density functional theory|J. Comput. Chem.|2011|32|1456–1465|10.1002/jcc.21759',
    'd4': 'Caldeweyher, E.; Ehlert, S.; Hansen, A.; Neugebauer, H.; Spicher, S.; Bannwarth, C.; Grimme, S.|A generally applicable atomic-charge dependent London dispersion correction|J. Chem. Phys.|2019|150|154122|10.1063/1.5090222',
    'pople': 'Hehre, W. J.; Ditchfield, R.; Pople, J. A.|Self-Consistent Molecular Orbital Methods. XII. Further Extensions of Gaussian-Type Basis Sets for Use in Molecular Orbital Studies of Organic Molecules|J. Chem. Phys.|1972|56|2257–2261|10.1063/1.1677527',
    'polar': 'Hariharan, P. C.; Pople, J. A.|The influence of polarization functions on molecular orbital hydrogenation energies|Theor. Chim. Acta|1973|28|213–222|10.1007/BF00533485',
    'pople311': 'Krishnan, R.; Binkley, J. S.; Seeger, R.; Pople, J. A.|Self-consistent molecular orbital methods. XX. A basis set for correlated wave functions|J. Chem. Phys.|1980|72|650–654|10.1063/1.438955',
    'mclean': 'McLean, A. D.; Chandler, G. S.|Contracted Gaussian basis sets for molecular calculations. I. Second row atoms, Z=11–18|J. Chem. Phys.|1980|72|5639–5648|10.1063/1.438980',
    'diffuse': 'Clark, T.; Chandrasekhar, J.; Spitznagel, G. W.; Schleyer, P. v. R.|Efficient diffuse function-augmented basis sets for anion calculations. III. The 3-21+G basis set for first-row elements, Li–F|J. Comput. Chem.|1983|4|294–301|10.1002/jcc.540040303',
    'sto3g': 'Hehre, W. J.; Stewart, R. F.; Pople, J. A.|Self-Consistent Molecular-Orbital Methods. I. Use of Gaussian Expansions of Slater-Type Atomic Orbitals|J. Chem. Phys.|1969|51|2657–2664|10.1063/1.1672392',
    '321g': 'Binkley, J. S.; Pople, J. A.; Hehre, W. J.|Self-consistent molecular orbital methods. 21. Small split-valence basis sets for first-row elements|J. Am. Chem. Soc.|1980|102|939–947|10.1021/ja00523a008',
    'def2': 'Weigend, F.; Ahlrichs, R.|Balanced basis sets of split valence, triple zeta valence and quadruple zeta valence quality for H to Rn: Design and assessment of accuracy|Phys. Chem. Chem. Phys.|2005|7|3297–3305|10.1039/b508541a',
    'def2d': 'Rappoport, D.; Furche, F.|Property-optimized Gaussian basis sets for molecular response calculations|J. Chem. Phys.|2010|133|134105|10.1063/1.3484283',
    'madef2': 'Zheng, J.; Xu, X.; Truhlar, D. G.|Minimally augmented Karlsruhe basis sets|Theor. Chem. Acc.|2011|128|295–305|10.1007/s00214-010-0846-z',
    'ahlrichs1': 'Schäfer, A.; Horn, H.; Ahlrichs, R.|Fully optimized contracted Gaussian basis sets for atoms Li to Kr|J. Chem. Phys.|1992|97|2571–2577|10.1063/1.463096',
    'ahlrichs2': 'Schäfer, A.; Huber, C.; Ahlrichs, R.|Fully optimized contracted Gaussian basis sets of triple zeta valence quality for atoms Li to Kr|J. Chem. Phys.|1994|100|5829–5835|10.1063/1.467146',
    'cc': 'Dunning, T. H., Jr.|Gaussian basis sets for use in correlated molecular calculations. I. The atoms boron through neon and hydrogen|J. Chem. Phys.|1989|90|1007–1023|10.1063/1.456153',
    'augcc': 'Kendall, R. A.; Dunning, T. H., Jr.; Harrison, R. J.|Electron affinities of the first-row atoms revisited. Systematic basis sets and wave functions|J. Chem. Phys.|1992|96|6796–6806|10.1063/1.462569',
    'ccp': 'Woon, D. E.; Dunning, T. H., Jr.|Gaussian basis sets for use in correlated molecular calculations. III. The atoms aluminum through argon|J. Chem. Phys.|1993|98|1358–1371|10.1063/1.464303',
    'lanl1': 'Hay, P. J.; Wadt, W. R.|Ab initio effective core potentials for molecular calculations. Potentials for the transition metal atoms Sc to Hg|J. Chem. Phys.|1985|82|270–283|10.1063/1.448799',
    'lanl2': 'Wadt, W. R.; Hay, P. J.|Ab initio effective core potentials for molecular calculations. Potentials for main group elements Na to Bi|J. Chem. Phys.|1985|82|284–298|10.1063/1.448800',
    'lanl3': 'Hay, P. J.; Wadt, W. R.|Ab initio effective core potentials for molecular calculations. Potentials for K to Au including the outermost core orbitals|J. Chem. Phys.|1985|82|299–310|10.1063/1.448975',
    'sdd1': 'Dolg, M.; Wedig, U.; Stoll, H.; Preuss, H.|Energy-adjusted ab initio pseudopotentials for the first row transition elements|J. Chem. Phys.|1987|86|866–872|10.1063/1.452288',
    'sdd2': 'Andrae, D.; Häußermann, U.; Dolg, M.; Stoll, H.; Preuß, H.|Energy-adjusted ab initio pseudopotentials for the second and third row transition elements|Theor. Chim. Acta|1990|77|123–141|10.1007/BF01114537',
    'smd': 'Marenich, A. V.; Cramer, C. J.; Truhlar, D. G.|Universal Solvation Model Based on Solute Electron Density and on a Continuum Model of the Solvent Defined by the Bulk Dielectric Constant and Atomic Surface Tensions|J. Phys. Chem. B|2009|113|6378–6396|10.1021/jp810292n',
    'cpcm1': 'Barone, V.; Cossi, M.|Quantum Calculation of Molecular Energies and Energy Gradients in Solution by a Conductor Solvent Model|J. Phys. Chem. A|1998|102|1995–2001|10.1021/jp9716997',
    'cpcm2': 'Cossi, M.; Rega, N.; Scalmani, G.; Barone, V.|Energies, structures, and electronic properties of molecules in solution with the C-PCM solvation model|J. Comput. Chem.|2003|24|669–681|10.1002/jcc.10189',
    'iefpcm': 'Tomasi, J.; Mennucci, B.; Cammi, R.|Quantum Mechanical Continuum Solvation Models|Chem. Rev.|2005|105|2999–3094|10.1021/cr9904009',
    'iefpcm2': 'Scalmani, G.; Frisch, M. J.|Continuous surface charge polarizable continuum models of solvation. I. General formalism|J. Chem. Phys.|2010|132|114110|10.1063/1.3359469',
    'cosmo': 'Klamt, A.; Schüürmann, G.|COSMO: a new approach to dielectric screening in solvents with explicit expressions for the screening energy and its gradient|J. Chem. Soc., Perkin Trans. 2|1993||799–805|10.1039/P29930000799',
    'alpb': 'Ehlert, S.; Stahn, M.; Spicher, S.; Grimme, S.|Robust and Efficient Implicit Solvation Model for Fast Semiempirical Methods|J. Chem. Theory Comput.|2021|17|4250–4261|10.1021/acs.jctc.1c00471',
    'orca1': 'Neese, F.|The ORCA program system|WIREs Comput. Mol. Sci.|2012|2|73–78|10.1002/wcms.81',
    'orca4': 'Neese, F.|Software update: the ORCA program system, version 4.0|WIREs Comput. Mol. Sci.|2018|8|e1327|10.1002/wcms.1327',
    'orca2020': 'Neese, F.; Wennmohs, F.; Becker, U.; Riplinger, C.|The ORCA quantum chemistry program package|J. Chem. Phys.|2020|152|224108|10.1063/5.0004608',
    'orca5': 'Neese, F.|Software update: The ORCA program system—Version 5.0|WIREs Comput. Mol. Sci.|2022|12|e1606|10.1002/wcms.1606',
    'orca6': 'Neese, F.|Software Update: The ORCA Program System—Version 6.0|WIREs Comput. Mol. Sci.|2025|15|e70019|10.1002/wcms.70019',
    'nwchem': 'Aprà, E.; Bylaska, E. J.; de Jong, W. A.; Govind, N.; Kowalski, K.; Straatsma, T. P.; Valiev, M.; van Dam, H. J. J.; Alexeev, Y.; Anchell, J.; et al.|NWChem: Past, present, and future|J. Chem. Phys.|2020|152|184102|10.1063/5.0004997',
    'psi4': 'Smith, D. G. A.; Burns, L. A.; Simmonett, A. C.; Parrish, R. M.; Schieber, M. C.; Galvelis, R.; Kraus, P.; Kruse, H.; Di Remigio, R.; Alenaizan, A.; et al.|PSI4 1.4: Open-source software for high-throughput quantum chemistry|J. Chem. Phys.|2020|152|184108|10.1063/5.0006002',
    'quick': 'Manathunga, M.; Miao, Y.; Mu, D.; Götz, A. W.; Merz, K. M., Jr.|Parallel Implementation of Density Functional Theory Methods in the Quantum Interaction Computational Kernel Program|J. Chem. Theory Comput.|2020|16|4315–4326|10.1021/acs.jctc.0c00290',
    'quick2': 'Manathunga, M.; Jin, C.; Cruzeiro, V. W. D.; Miao, Y.; Mu, D.; Arumugam, K.; Keipert, K.; Aktulga, H. M.; Merz, K. M., Jr.; Götz, A. W.|Harnessing the Power of Multi-GPU Acceleration into the Quantum Interaction Computational Kernel Program|J. Chem. Theory Comput.|2021|17|3955–3966|10.1021/acs.jctc.1c00145',
    'qrrho': 'Grimme, S.|Supramolecular Binding Thermodynamics by Dispersion-Corrected Density Functional Theory|Chem. - Eur. J.|2012|18|9955–9964|10.1002/chem.201200497',
}


if __name__ == '__main__':
    sys.exit(main())
