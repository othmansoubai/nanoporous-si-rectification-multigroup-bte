#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
p6_chak.py  --  the published structures of Chakraborty et al., J. Appl. Phys. 126, 184303 (2019)
                (arXiv 1911.06423), rebuilt as periodic strip cells for p6_strip.py
=================================================================================================

INTERPRETATION (fixed 27 November 2026 from the text and Figs. 1, 2, 4, 7, 8 of the arXiv version,
BEFORE any calculation on these structures; ambiguities are listed with the choice made)
    Domain 1000 nm along the heat flow (contacts at x = 0 and 1000 nm), pore diameter D = 50 nm,
    'Forward' = pores near the hot (left) contact. Their top/bottom boundaries are not specified:
    here the cell is PERIODIC in y with the period of the arrangement (100 nm for the rectangular
    family = five rows in their 500 nm width; 500 nm for the triangular family). Pore walls diffuse
    (theirs are specular: stated as a limitation).

    x position  'pores placed x = 100 nm (200 nm) from the domain edge': taken as the GAP from the hot
                contact to the first pore surface (first column centre at x + 25 nm). [Fig. 1 suggests
                the centre; sensitivity case A100c uses the centre.]
    porosity    the text gives 8 % for the basis A (20 pores of 50 nm in 1000 x 500 nm = 7.85 %), i.e.
                four columns of five rows at 100 nm pitch; the schematics of Figs. 1 and 4 draw four
                rows. Primary: the text (period 100 nm). [Sensitivity A100s: four rows at y = 100-400 nm
                in a 500 nm period, the drawing of Fig. 1.]
    A  basis: 4 columns, x pitch 100 nm (neck 50 nm)
    B  compressed: 'halved inter-pore separation' in x: x pitch 75 nm (neck 25 nm)
    C  staggered: A with columns 2 and 4 shifted by 50 nm in y
    D  compressed + staggered, 'inter-pore distance 12.5 nm': x pitch 37.5 nm with the 50 nm stagger,
       so that the nearest (diagonal) neck is 12.5 nm (the cluster width of Fig. 4 D)
    E  oblique, 'right-triangular': 15 pores, column k = 0..4 holds 5 - k pores, top-aligned
       (y = 450, 350, ... nm), x pitch 100 nm, period 500 nm
    F  triangular: 15 pores, column k holds 5 - k pores staggered by 50 nm per column
       (y = 50 + 50 k + 100 j), apex at mid-height pointing to the cold side, period 500 nm
    G  graded triangular, APPROXIMATE (the text gives no numbers): 8 columns at x pitch 100 nm, column
       k holds 8 - k pores at 62.5 nm pitch (neck 12.5 nm), staggered by 31.25 nm per column
    (Hierarchical H and I and the compressed triangular cases of Fig. 8 need 10 nm pores: optional.)

    Their values (R = kF/kR - 1, %): A 11 (x = 200) / 18 (x = 100); B 20 (22 in Fig. 4) / 28;
    C 24 / 35 (34 in Fig. 7); D 31 (32 in Fig. 4) / 44 (45 in Fig. 4); E ~22; F 45 (44 in Fig. 7);
    G ~31 (32 in Fig. 7). No uncertainties given.

Prepared with Claude for O. Soubai, 27 November 2026.
"""

R_PORE = 25.0
LX = 1000.0

PUBLISHED = {            # (x gap nm, structure) -> R in their convention (text values)
    ('A', 200): 11.0, ('A', 100): 18.0, ('B', 200): 20.0, ('B', 100): 28.0, ('C', 200): 24.0,
    ('C', 100): 35.0, ('D', 200): 31.0, ('D', 100): 44.0, ('E', 100): 22.0, ('F', 100): 45.0,
    ('G', 100): 31.0,
}


def structure(name, gap=100.0, centre=False):
    """Returns (Lx nm, H nm, pores [(x, y, r) nm]) of one published structure."""
    x0 = gap if centre else gap + R_PORE                 # first column centre
    r = R_PORE
    if name in ('A', 'B', 'C', 'D'):
        pitch = {'A': 100.0, 'B': 75.0, 'C': 100.0, 'D': 37.5}[name]
        stagger = name in ('C', 'D')
        pores = [(x0 + pitch * k, (0.0 if (stagger and k % 2) else 50.0), r) for k in range(4)]
        return LX, 100.0, pores
    if name == 'A_fig1':                                 # four rows at 100-400 nm in a 500 nm period
        return LX, 500.0, [(x0 + 100.0 * k, 100.0 + 100.0 * j, r) for k in range(4) for j in range(4)]
    if name == 'E':
        return LX, 500.0, [(x0 + 100.0 * k, 450.0 - 100.0 * j, r) for k in range(5) for j in range(5 - k)]
    if name == 'F':
        return LX, 500.0, [(x0 + 100.0 * k, 50.0 + 50.0 * k + 100.0 * j, r) for k in range(5) for j in range(5 - k)]
    if name == 'G':
        return LX, 500.0, [(x0 + 100.0 * k, 31.25 + 31.25 * k + 62.5 * j, r) for k in range(8) for j in range(8 - k)]
    raise ValueError(name)


CASES = {                # label -> (structure, gap, centre interpretation)
    'A200': ('A', 200, False), 'A100': ('A', 100, False), 'B200': ('B', 200, False), 'B100': ('B', 100, False),
    'C200': ('C', 200, False), 'C100': ('C', 100, False), 'D200': ('D', 200, False), 'D100': ('D', 100, False),
    'E100': ('E', 100, False), 'F100': ('F', 100, False), 'G100': ('G', 100, False),
    'A100c': ('A', 100, True), 'A100s': ('A_fig1', 100, False),
}


def porosity(name):
    import math
    s, gap, c = CASES[name]
    Lx, H, pores = structure(s, gap, c)
    return 100.0 * sum(math.pi * p[2] ** 2 for p in pores) / (Lx * H)
