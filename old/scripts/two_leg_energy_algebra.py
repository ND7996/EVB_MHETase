#!/usr/bin/env python3
"""Arithmetic helpers for combining two EVB legs on one profile. Pure bookkeeping: they contain NO physical parameters and cannot supply any.
Convention: AEI(R)=0; leg 1: R->TS3->I; leg 2: I->TS4->P. All energies in kcal/mol.
Apparent barrier = highest TS minus the lowest minimum that precedes it (not a full energetic-span/turnover analysis)."""
import math


def ground_energy(e1, e2, h12):
    """Lower eigenvalue of [[e1,h12],[h12,e2]] (e2 already includes alpha)."""
    return (e1 + e2) / 2 - math.sqrt(((e1 - e2) / 2) ** 2 + h12 ** 2)


def two_leg_profile(dg1, dg_ts1, dg2, dg_ts2):
    """dg1/dg2: reaction free energies of legs 1/2; dg_ts1/dg_ts2: LOCAL forward barriers (each from its own reactant basin)."""
    G = {'R': 0.0, 'TS3': dg_ts1, 'I': dg1, 'TS4': dg1 + dg_ts2, 'P': dg1 + dg2}
    return G


def apparent_barrier(G):
    pre = {'TS3': ['R'], 'TS4': ['R', 'I']}
    best = {ts: G[ts] - min(G[m] for m in mins) for ts, mins in pre.items()}
    return max(best.values()), best


def targets_needed_per_leg():
    """Each leg has two EVB parameters (alpha, H12); they are fixed by two independent targets for THAT leg: a reaction free energy and a barrier."""
    return {'parameters_per_leg': 2, 'independent_targets_per_leg': 2, 'total_parameters': 4, 'total_targets_needed': 4}
