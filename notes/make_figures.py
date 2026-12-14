"""Rebuild the note's figures from archived solver logs and physical slices.

Run with Python 3, NumPy and Matplotlib from any directory. The slice table was
exported with scf_tilted_bhns --sample from mass-N15.id, in y=0. The first grid
is 161 x 61 on x=[-30,28], z=[-9,9], followed by a 121 x 121 star zoom on
x=[-26.5,-13.5], z=[-6.5,6.5]. All positions are physical Cartesian coordinates.
"""
import re
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Circle

ROOT = Path(__file__).resolve().parent
DATA, OUT = ROOT / 'data', ROOT / 'figures'
OUT.mkdir(exist_ok=True)
NAVY, BLUE, TEAL, AMBER = '#1f3a5f', '#3b82f6', '#0f766e', '#b45309'
plt.rcParams.update({
    'font.family': 'DejaVu Sans', 'font.size': 9.5, 'mathtext.fontset': 'stix',
    'axes.labelsize': 10, 'axes.titlesize': 11, 'axes.titleweight': 'medium',
    'axes.spines.top': False, 'axes.spines.right': False,
    'axes.edgecolor': '#64748b', 'axes.labelcolor': NAVY, 'text.color': NAVY,
    'xtick.color': '#475569', 'ytick.color': '#475569',
    'pdf.fonttype': 42, 'savefig.bbox': 'tight', 'savefig.pad_inches': .04,
})

def save(fig, name):
    fig.savefig(OUT / (name + '.pdf'))
    plt.close(fig)


def history(tag):
    lines = (DATA / ('solve-' + tag + '.log')).read_text().splitlines()
    sectors = {'odd': [], 'even': []}
    masses = []
    sweep = 0
    for line in lines:
        hit = re.fullmatch(r'sweep (\d+) sector (odd|even) residual (\S+)', line)
        if hit:
            sweep = int(hit[1])
            sectors[hit[2]].append((sweep, float(hit[3])))
        if line.startswith('oversampled_Mb '):
            words = line.split()
            masses.append((sweep, float(words[words.index('target_error') + 1])))
    return sectors, np.array(masses)


def convergence():
    fig, axes = plt.subplots(1, 2, figsize=(7.25, 2.85), layout='constrained', sharey=True)
    for tag, ax in zip(('N11', 'N15'), axes):
        sectors, masses = history(tag)
        for key, color, marker, label in [('odd', TEAL, 'o', 'Odd block'), ('even', BLUE, 's', 'Even block')]:
            xy = np.array(sectors[key])
            ax.semilogy(xy[:, 0], xy[:, 1], color=color, marker=marker, ms=3.6, lw=1.25, label=label)
        for sweep in masses[:-1, 0]:
            ax.axvspan(sweep+.15, sweep+.85, color=AMBER, alpha=.10, lw=0)
        ax.axhline(1e-8, color='#64748b', ls='--', lw=.9, label=r'$10^{-8}$ threshold')
        ax.set(xlabel='SCF sweep', title=tag, ylim=(1e-13, 2), xticks=range(0, 17, 4))
        ax.grid(axis='y', color='#e2e8f0', lw=.5)
    axes[0].set_ylabel('Maximum discrete residual')
    axes[1].legend(frameon=False, fontsize=8, loc='upper right')
    save(fig, 'convergence')


def mass_control():
    fig, axes = plt.subplots(1, 2, figsize=(7.25, 2.8), layout='constrained')
    for tag, color, marker in [('N11', BLUE, 'o'), ('N15', TEAL, 's')]:
        _, masses = history(tag)
        axes[0].semilogy(np.arange(len(masses)), abs(masses[:, 1]), marker=marker, ms=5, color=color, label=tag)
    axes[0].axhline(1e-8, color='#64748b', ls='--', lw=.9)
    axes[0].set(xlabel='Overintegrated mass check', ylabel=r'$|M_b-M_b^\star|$', xticks=range(5))
    axes[0].legend(frameon=False)
    tags = ['N11', 'N15']
    target = 1.48437446237
    mass_rows = np.genfromtxt(DATA/'mass-validation.csv', delimiter=',', names=True)
    old = mass_rows['cartesian_before'] - target
    new = mass_rows['cartesian_after'] - target
    x = np.arange(2)
    axes[1].bar(x-.17, abs(old), width=.32, color=AMBER, label='Collocation control')
    axes[1].bar(x+.17, abs(new), width=.32, color=TEAL, label='Volume control')
    axes[1].set(yscale='log', xticks=x, xticklabels=tags,
                ylabel=r'Independent $|M_b-M_b^\star|$', ylim=(1e-8, .03))
    axes[1].legend(frameon=False, fontsize=8)
    save(fig, 'mass_control')


def shell_errors():
    fig, axes = plt.subplots(1, 2, figsize=(7.25, 2.9), layout='constrained')
    for tag, color, marker in [('N11', BLUE, 'o'), ('N15', TEAL, 's')]:
        vals = []
        for line in (DATA / ('constraints_terms_' + tag + '.log')).read_text().splitlines():
            words = line.split()
            row = {k: float(v) for k, v in zip(words[::2], words[1::2])}
            if row['h'] == .004:
                vals.append(row)
        axes[0].semilogy(range(5), [v['H_abs_rms'] for v in vals], color=color, marker=marker, label=tag)
        axes[1].semilogy(range(5), [v['normalized_H'] for v in vals], color=color, marker=marker, label=tag)
        if tag == 'N15':
            axes[1].semilogy(range(5), [v['H_by_directional_terms'] for v in vals], color=AMBER,
                            marker='^', ls='--', label='N15, directional terms')
    for ax in axes:
        ax.set_xticks(range(5), ['0.28', '0.62', '0.86', '0.96', '0.985'])
        ax.axvline(2.5, color='#94a3b8', ls=':', lw=1)
        ax.set_xlabel(r'$r/5.9$  (left three)     $r/R_{\rm surf}$  (right two)', fontsize=8)
        ax.grid(axis='y', color='#e2e8f0', lw=.5)
    axes[0].set_ylabel(r'RMS$(\mathcal{H})$')
    axes[1].set_ylabel('Normalized Hamiltonian residual')
    axes[0].legend(frameon=False)
    axes[1].legend(frameon=False, fontsize=7.8)
    save(fig, 'shell_errors')


def infinity():
    fig, axes = plt.subplots(1, 2, figsize=(7.25, 2.8), layout='constrained')
    for tag, color, marker in [('N11', BLUE, 'o'), ('N15', TEAL, 's')]:
        lines = (DATA / ('virial-mass-' + tag + '.log')).read_text().splitlines()
        words = next(s for s in lines if s.startswith('surface_ADM ')).split()
        d = dict(zip(words[::2], map(float, words[1::2])))
        axes[0].plot([11 if tag == 'N11' else 15], [d['signed_virial']*1e5], marker=marker,
                     color=color, ms=7, label=tag, ls='none')
        radii, ma, mk = [], [], []
        for line in lines:
            if line.startswith('r ') and not line.startswith('r inf '):
                w = line.split()
                radii.append(float(w[1]))
                ma.append(float(w[w.index('mean_mass_psi') + 1]))
                mk.append(float(w[w.index('mean_mass_lapse') + 1]))
        if tag == 'N15':
            axes[1].semilogx(radii, ma, marker='o', color=TEAL, ms=3.5, label=r'$2r\langle\psi-1\rangle$')
            axes[1].semilogx(radii, mk, marker='s', color=BLUE, ms=3.5, label=r'$-r\langle\alpha-1\rangle$')
            axes[1].axhline(d['surface_ADM'], color=TEAL, ls=':', lw=.9)
            axes[1].axhline(d['surface_Komar_lapse'], color=BLUE, ls=':', lw=.9)
    axes[0].axhline(0, color='#64748b', lw=.8)
    axes[0].set(xticks=[11, 15], xlim=(9, 17), xlabel='Resolution N', ylabel=r'$10^5(M_{\rm ADM}-M_K)/M_{\rm ADM}$')
    axes[1].set(xlabel='Coordinate radius r', ylabel='Finite-radius mass estimate', ylim=(5.25, 5.355))
    axes[1].legend(frameon=False, fontsize=8, loc='lower right')
    save(fig, 'infinity')


def physical_fields():
    rows = np.genfromtxt(DATA/'slices-N15.csv', delimiter=',', names=True, dtype=None, encoding='utf8')
    a, b = rows[rows['grid'] == 0], rows[rows['grid'] == 1]
    fig = plt.figure(figsize=(7.25, 5.15), layout='constrained')
    gs = fig.add_gridspec(2, 2, height_ratios=[.85, 1.5])
    full = fig.add_subplot(gs[0, :])
    density = fig.add_subplot(gs[1, 0])
    parity = fig.add_subplot(gs[1, 1])
    x, z = a['x'].reshape(61, 161), a['z'].reshape(61, 161)
    psi = np.ma.masked_where(a['region'].reshape(61, 161) == 'excision', a['psi'].reshape(61, 161))
    image = full.pcolormesh(x, z, psi, cmap='viridis', shading='auto', rasterized=True, vmin=float(psi.min()), vmax=float(psi.max()))
    geom = np.loadtxt(DATA/'geometry.log', max_rows=1)
    full.add_patch(Circle((geom[1], 0), geom[2], color='#1e293b'))
    full.text(geom[1], 0, 'BH', color='white', ha='center', va='center', fontsize=9)
    full.text(geom[0], 0, 'NS', color='white', ha='center', va='center', fontsize=9)
    full.set(xlabel='x', ylabel='z', title=r'N15: physical $y=0$ slice, conformal factor $\psi$', aspect='equal')
    fig.colorbar(image, ax=full, fraction=.022, pad=.02)
    X, Z = b['x'].reshape(121, 121), b['z'].reshape(121, 121)
    star = b['region'].reshape(121, 121) == 'star'
    rho = b['rho'].reshape(121, 121)
    H = b['H'].reshape(121, 121)
    logrho = np.ma.masked_where(~star, np.log10(np.maximum(rho/rho.max(), 1e-8)))
    im = density.pcolormesh(X-geom[0], Z, logrho, cmap='magma', vmin=-4, vmax=0, shading='auto', rasterized=True)
    density.contour(X-geom[0], Z, star.astype(float), levels=[.5], colors=TEAL, linewidths=.8)
    fig.colorbar(im, ax=density, shrink=.8, pad=.03, label=r'$\log_{10}(\rho/\rho_{\max})$')
    odd = (H-H[::-1])/2
    common = star & star[::-1]
    maxodd = np.max(abs(odd[common]))
    scale = 10.**np.floor(np.log10(maxodd))
    im = parity.pcolormesh(X-geom[0], Z, np.ma.masked_where(~common, odd/scale),
                          cmap='RdBu_r', shading='auto', rasterized=True, vmin=-maxodd/scale, vmax=maxodd/scale)
    fig.colorbar(im, ax=parity, shrink=.8, pad=.03, label=r'$H_{\rm odd}/10^{%d}$' % int(np.log10(scale)))
    for ax in (density, parity):
        ax.set(xlabel=r'$x-c^x_{\rm NS}$', ylabel='z', aspect='equal')
        ax.axhline(0, color='#94a3b8', ls=':', lw=.6)
    density.set_title('Density and stellar surface')
    parity.set_title(r'$H_{\rm odd}=[H(x,z)-H(x,-z)]/2$')
    save(fig, 'physical_fields')
    (ROOT/'measured_numbers.tex').write_text(
        r'\newcommand{\sliceOddMax}{$%.3f\times10^{-5}$}' % (maxodd*1e5) + '\n')
    print('maximum physical odd H on paired interior samples', maxodd)


if __name__ == '__main__':
    convergence()
    mass_control()
    shell_errors()
    infinity()
    physical_fields()
