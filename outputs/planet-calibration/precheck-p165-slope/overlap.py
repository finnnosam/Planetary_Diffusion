"""Height within matched thickness bins. Development seeds only, journal 226."""
import argparse
from pathlib import Path

import numpy as np

from width import Width, earth, graph, run_params


class Overlap(Width):
    def read(self, t, z, cont, valid):
        out = []
        for g, thick, height, rock, ok in self.grids(t, z, cont, valid):
            high = ok & (height >= 4000.)
            edges = np.arange(55., 70.01, 2.5)
            groups = np.digitize(thick, edges*1000.)
            groups[~rock] = 0   # bin zero counts all cells outside the comparison
            out.append([np.bincount(groups[m], weights=g.area[m], minlength=edges.size+1)/1e12
                        for m in (ok, high)])
        return np.array(out)


def plot(reference, arms, path):
    """Measured areas and the within-bin substitution on the production grid."""
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.patches import Patch

    ink, paper, muted = '#16334b', '#fbfbf7', '#435a67'
    fig = plt.figure(figsize=(10, 5.6), facecolor=paper)
    fig.text(.055, .90, 'Thicker crust still leaves a gap at the surface', fontsize=19, weight='bold', color=ink)
    fig.text(.055, .835, 'Area with continental crust at least 55 km thick, in million km²', fontsize=12, color=muted)
    ax = fig.add_axes([.20, .285, .735, .435], facecolor=paper)
    rows = bins(np.stack((reference, *arms.mean(axis=1))), 2)
    total = rows[:, 0].sum(axis=1)
    high = rows[:, 1].sum(axis=1)
    expected = rows[:, 0] @ (rows[0, 1]/rows[0, 0])
    colors = ['#55204b', '#a5d1c1', '#dce4e6']
    for i, y in enumerate([2, 1, 0]):
        for width, color in zip([total[i], expected[i], high[i]], colors[::-1]):
            ax.barh(y, width, height=.59, color=color)
        ax.text(-.08, y, ['Earth', 'Default', 'New slope'][i], va='center', ha='right', fontsize=12, weight='bold', color=ink)
        ax.text(total[i]+.05, y, f'{total[i]:.2f}', va='center', fontsize=11, color=ink)
        ax.annotate(f'{high[i]:.2f}', xy=(high[i], y+.29), xytext=(0, 4), textcoords='offset points',
                    ha='center', fontsize=10, weight='bold', color=colors[0])
        if i:
            ax.text(expected[i]-.04, y, f'{expected[i]:.2f}', va='center', ha='right', fontsize=11, color=ink)
    ax.set_xlim(0, 4.4)
    ax.set_ylim(-.48, 2.78)
    ax.axis('off')
    labels = ['Reaches 4 km', 'Additional area at Earth’s rates', 'Remaining thick crust']
    fig.legend(handles=[Patch(color=c, label=l) for c, l in zip(colors, labels)], ncol=3, labelcolor=ink,
               bbox_to_anchor=(.044, .19), loc='lower left', frameon=False, handlelength=1.3, fontsize=10.5)
    fig.text(.055, .13, 'Green extends each bar to the area that would reach 4 km if the fraction in each 5 km thickness band',
             color=muted, fontsize=10)
    fig.text(.055, .09, 'matched Earth. This comparison holds the model’s crust distribution fixed.', color=muted, fontsize=10)
    fig.text(.055, .035, 'Six development worlds  /  Final 40 Myr  /  46 km grid  /  Earth from CRUST1.0 and ETOPO, ice excluded',
             color=ink, fontsize=9)
    fig.savefig(path, dpi=150)
    plt.close(fig)


def bins(x, step):
    # Combine adjacent bins below 70 km, keep the open upper end intact.
    a = x[..., 1:-1]
    pairs = a.reshape(*a.shape[:-1], -1, step).sum(axis=-1)
    return np.concatenate((pairs, x[..., -1:]), axis=-1)


def report(ref, samples, step):
    total, overlap = bins(ref, step)
    if not (total > 0).all():
        raise ValueError('Unobserved Earth bin')
    rate = overlap/total
    print('Earth outside %.3f, overlap %.3f' % (ref[1, 0], overlap.sum()))
    print('Earth bin %', (rate*100).round(1))
    for label, sample in zip(('A', 'B'), samples):
        total, overlap_arm = bins(sample.mean(axis=0), step)
        observed = overlap_arm.sum()
        predicted = total @ rate
        recovery = (predicted-observed)/(overlap.sum()-observed)
        print(label, 'area by bin', total.round(3), 'high by bin', overlap_arm.round(3))
        print(label, 'outside %.3f, overlap %.3f, substituted %.3f, recovery %.1f%%' %
              (sample[:, 1, 0].mean(), observed, predicted, 100*recovery))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('sweep', type=Path)
    sweep = parser.parse_args().sweep
    reader = Overlap(graph())
    e = earth(run_params(sweep/'flow_slope-uniform'/'seed1001'))
    reference = reader.read(e['Tc'], e['z'], e['cont'], ~e['ice'])
    arms = np.array([[reader.seed(sweep/f'flow_slope-{rule}'/f'seed{s}') for s in range(1001, 1007)]
                     for rule in ('uniform', 'column')])
    plot(reference[0], arms[:, :, 0], sweep/'reviews'/'root-overlap.png')
    for idx, n in enumerate((217, 91)):
        for step in (2, 1):
            print(f'Grid {n}, {step*2.5} km bins. All areas in million km2.')
            report(reference[idx], arms[:, :, idx], step)
