"""Display EVB profiles relative to the detected reactant, preserving missing bins."""
import csv
import json
from pathlib import Path
import numpy as np


def relative_profile(gap, ground):
    """Use the analysis-selected reactant, never the global/product minimum."""
    x = np.asarray(gap, dtype=float)
    y = np.asarray([np.nan if v is None else v for v in ground['evb_ground_kcal_mol']], dtype=float)
    reactant = ground.get('reactant')
    if reactant is None:
        raise ValueError('No reactant basin identified; cannot reference the profile.')
    i = int(reactant['index'])
    if x.shape != y.shape or not 0 <= i < len(y) or not np.isfinite(y[i]):
        raise ValueError('Invalid reactant index or profile arrays.')
    origin = float(y[i])
    return x, y - origin, origin


def plot_referenced_profile(ax, gap, ground, step, issues=()):
    x, y, origin = relative_profile(gap, ground)
    ax.plot(x, y, 'o-', ms=3, color='#2a6fbb', label='Preliminary single-replica EVB profile')
    ax.axhline(0, color='0.6', linewidth=0.8)
    r = int(ground['reactant']['index'])
    ax.plot(x[r], 0, 'o', color='#247543')
    ax.annotate('Reactant = 0', (x[r], 0), xytext=(6, 12), textcoords='offset points')
    ts = ground.get('rate_limiting_transition_state')
    # A numerical target match across a missing bin is not a trustworthy barrier.
    disconnected = not np.isfinite(y).all()
    if ts is not None:
        j = int(ts['index'])
        disconnected = disconnected or not np.isfinite(y[min(r,j):max(r,j)+1]).all()
    barrier = ground.get('dg_dagger_kcal_mol')
    if issues or disconnected:
        status = 'Unresolved profile: barrier not validated'
    elif barrier is None or ts is None:
        status = 'No resolved activation barrier identified'
    else:
        j = int(ts['index'])
        ax.annotate('', xy=(x[j], y[j]), xytext=(x[j], 0),
                    arrowprops={'arrowstyle':'<->', 'color':'#a33920'})
        ax.annotate(f'Activation barrier = {float(barrier):+.3f} kcal/mol',
                    (x[j], y[j]), xytext=(8, 15), textcoords='offset points', fontsize=9)
        status = f'Positive activation barrier: {float(barrier):.3f} kcal/mol'
    name = 'AEI' if str(step) == '1' else 'TI2'
    ax.set_xlabel('Energy gap (kcal/mol)')
    ax.set_ylabel(f'Free energy relative to {name} (kcal/mol)')
    ax.set_title(f'Step {step}: reactant-referenced EVB profile\n{status}', fontsize=10)
    return x, y, origin


def save_referenced_profile(prefix, gap, ground, step, issues=()):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    prefix = Path(prefix)
    fig, ax = plt.subplots(figsize=(9, 5.5))
    x, y, origin = plot_referenced_profile(ax, gap, ground, step, issues)
    fig.tight_layout()
    fig.savefig(str(prefix) + '_profile.png', dpi=180, bbox_inches='tight')
    fig.savefig(str(prefix) + '_profile.svg', bbox_inches='tight')
    plt.close(fig)
    with open(str(prefix) + '_profile.csv', 'w', newline='') as stream:
        writer = csv.writer(stream)
        writer.writerow(['energy_gap_kcal_mol','free_energy_relative_to_reactant_kcal_mol'])
        writer.writerows((float(a),float(b) if np.isfinite(b) else '') for a,b in zip(x,y))
    report = {'step':str(step),'reference':'reactant','subtracted_origin_kcal_mol':origin,
              'barrier_kcal_mol':ground.get('dg_dagger_kcal_mol'),
              'reaction_free_energy_kcal_mol':ground.get('dg0_kcal_mol'),
              'profile_issues':list(issues),'single_replica_target_match':True,
              'note':'Only a constant energy reference is shifted. Missing bins are not interpolated. No convergence or predictive validation is implied.'}
    Path(str(prefix) + '_profile.json').write_text(json.dumps(report, indent=2, allow_nan=False)+'\n')
