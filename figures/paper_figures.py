"""
Paper 16 Figures: Yang-Mills Mass Gap as Spectral Resonance
Selina Stenberg with Claude Anthropic, March 2026

Generates three publication-quality figures:
  Figure 1: gap/bw vs L (resonance crossing at 1/24)
  Figure 2: (gap/bw) * L^2 convergence to 2pi^2/3
  Figure 3: T75 subgraph on Eisenstein torus (L=6)
"""

import numpy as np
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.lines import Line2D

# ── Shared settings ──────────────────────────────────────────────────
plt.rcParams.update({
    'font.family': 'serif',
    'font.size': 11,
    'axes.linewidth': 0.8,
    'xtick.direction': 'in',
    'ytick.direction': 'in',
    'xtick.major.width': 0.8,
    'ytick.major.width': 0.8,
    'figure.dpi': 300,
})

SEED = 42
np.random.seed(SEED)

# ── Gap formula ──────────────────────────────────────────────────────
def gap_over_bw(L):
    """Exact T75 Laplacian gap / bandwidth for torus period L."""
    c = np.cos(2 * np.pi / L)
    gap = 2 - 2 * c  # simplified from 3 - sqrt((1+2c)^2)
    return gap / 6.0


# ══════════════════════════════════════════════════════════════════════
# FIGURE 1 — Resonance crossing
# ══════════════════════════════════════════════════════════════════════
def figure1():
    fig, ax = plt.subplots(figsize=(7, 4.5))

    # Continuous curve (dense sampling)
    L_cont = np.linspace(3.01, 30, 1000)
    ratio_cont = gap_over_bw(L_cont)
    ax.plot(L_cont, ratio_cont, 'k-', linewidth=1.5, zorder=3)

    # Discrete lattice points (L divisible by 3)
    L_pts = np.array([3, 6, 9, 12, 15, 18, 21, 24])
    ratio_pts = gap_over_bw(L_pts)
    ax.plot(L_pts, ratio_pts, 'ko', markersize=6, zorder=5)

    # 1/24 horizontal line
    ax.axhline(y=1/24, color='#c0392b', linestyle='--', linewidth=1.2,
               label=r'$\Delta = 1/24$', zorder=2)

    # h(E6) = 12 vertical line
    ax.axvline(x=12, color='#2980b9', linestyle=':', linewidth=1.2,
               label=r'$h(E_6) = 12$', zorder=2)

    # L_res vertical line
    L_res = 2 * np.pi / np.arccos(7/8)
    ax.axvline(x=L_res, color='#27ae60', linestyle='-.', linewidth=1.0,
               label=r'$L_{\mathrm{res}} = %.4f$' % L_res, zorder=2)

    # Mark the resonance crossing
    ax.plot(L_res, 1/24, 's', color='#27ae60', markersize=8, zorder=6,
            markeredgecolor='k', markeredgewidth=0.5)

    # Mark L=12 value
    val_12 = gap_over_bw(12)
    ax.plot(12, val_12, 'D', color='#2980b9', markersize=8, zorder=6,
            markeredgecolor='k', markeredgewidth=0.5)

    # Annotation: exact value at L=12
    ax.annotate(
        r'$(2{-}\sqrt{3})/6$',
        xy=(12, val_12), xytext=(16.5, 0.10),
        fontsize=10, color='#2980b9',
        arrowprops=dict(arrowstyle='->', color='#2980b9', lw=1.0),
        zorder=7
    )

    # Annotation: resonance point
    ax.annotate(
        r'$\cos(2\pi/L) = 7/8$',
        xy=(L_res, 1/24), xytext=(17, 0.065),
        fontsize=10, color='#27ae60',
        arrowprops=dict(arrowstyle='->', color='#27ae60', lw=1.0),
        zorder=7
    )

    # Shade the deviation
    ax.fill_between([11.5, 12.5], 1/24, val_12, alpha=0.15, color='#8e44ad',
                     zorder=1)
    ax.text(14.5, (1/24 + val_12)/2 + 0.005,
            r'$7.18\%$',
            fontsize=10, fontweight='bold', color='#8e44ad', va='center')

    ax.set_xlabel(r'Torus period $L$', fontsize=12)
    ax.set_ylabel(r'gap / bandwidth', fontsize=12)
    ax.set_xlim(2.5, 26)
    ax.set_ylim(-0.005, 0.20)
    ax.legend(loc='upper right', fontsize=10, framealpha=0.9)
    ax.set_title('Figure 1: Spectral resonance of the T$_{75}$ Eisenstein torus',
                 fontsize=12, pad=10)

    fig.tight_layout()
    fig.savefig('figure1_resonance.png', dpi=300, bbox_inches='tight')
    fig.savefig('figure1_resonance.pdf', bbox_inches='tight')
    print('Figure 1 saved.')
    plt.close(fig)


# ══════════════════════════════════════════════════════════════════════
# FIGURE 2 — Convergence product
# ══════════════════════════════════════════════════════════════════════
def figure2():
    fig, ax = plt.subplots(figsize=(7, 4.5))

    # Compute for many L values
    L_vals = np.arange(6, 61, 3)  # L divisible by 3
    products = gap_over_bw(L_vals) * L_vals**2

    # Also dense curve
    L_cont = np.linspace(4, 60, 500)
    prod_cont = gap_over_bw(L_cont) * L_cont**2

    ax.plot(L_cont, prod_cont, 'k-', linewidth=1.2, zorder=3)
    ax.plot(L_vals, products, 'ko', markersize=5, zorder=5)

    # Asymptote: 2pi^2/3
    target = 2 * np.pi**2 / 3
    ax.axhline(y=target, color='#c0392b', linestyle='--', linewidth=1.2,
               label=r'$2\pi^2/3 \approx %.3f$' % target, zorder=2)

    # Mark L=12
    prod_12 = gap_over_bw(12) * 144
    ax.plot(12, prod_12, 'D', color='#2980b9', markersize=8, zorder=6,
            markeredgecolor='k', markeredgewidth=0.5,
            label=r'$L = h(E_6) = 12$: %.3f' % prod_12)

    ax.set_xlabel(r'Torus period $L$', fontsize=12)
    ax.set_ylabel(r'$(\mathrm{gap}/\mathrm{bw}) \times L^2$', fontsize=12)
    ax.set_xlim(3, 62)
    ax.set_ylim(5.8, 6.7)
    ax.legend(loc='lower right', fontsize=10, framealpha=0.9)
    ax.set_title(r'Figure 2: Convergence of gap$/\,$bw $\times\, L^2$ to $2\pi^2/3$',
                 fontsize=12, pad=10)

    fig.tight_layout()
    fig.savefig('figure2_convergence.png', dpi=300, bbox_inches='tight')
    fig.savefig('figure2_convergence.pdf', bbox_inches='tight')
    print('Figure 2 saved.')
    plt.close(fig)


# ══════════════════════════════════════════════════════════════════════
# FIGURE 3 — T75 subgraph on Eisenstein torus (L=6)
# ══════════════════════════════════════════════════════════════════════
def figure3():
    L = 6
    fig, ax = plt.subplots(figsize=(7, 6.5))

    # Eisenstein lattice vectors
    a1 = np.array([1.0, 0.0])
    a2 = np.array([0.5, np.sqrt(3)/2])

    # Generate all lattice points
    nodes = {}
    for a in range(L):
        for b in range(L):
            pos = a * a1 + b * a2
            chirality = (a + b) % 3  # 0 = Z62, 1 = chir+, 2 = chir-
            nodes[(a, b)] = {'pos': pos, 'chir': chirality}

    # Colors
    colors = {0: '#bdc3c7', 1: '#e74c3c', 2: '#3498db'}  # grey, red, blue
    labels = {0: r'$Z_{62}$', 1: r'$T_{75}$ (chir $+1$)', 2: r'$T_{75}$ (chir $-1$)'}

    # Eisenstein neighbor offsets
    offsets = [(1,0), (-1,0), (0,1), (0,-1), (1,1), (-1,-1)]

    # Draw edges first
    # Full lattice edges (light grey)
    drawn_edges = set()
    for (a, b), info in nodes.items():
        for da, db in offsets:
            na, nb = (a+da) % L, (b+db) % L
            edge = tuple(sorted(((a,b), (na,nb))))
            if edge in drawn_edges:
                continue
            drawn_edges.add(edge)

            p1 = info['pos']
            p2_raw = nodes[(na, nb)]['pos']

            # Handle wrapping: draw edge only if points are close
            diff = p2_raw - p1
            if np.linalg.norm(diff) < 1.5:
                ax.plot([p1[0], p2_raw[0]], [p1[1], p2_raw[1]],
                        '-', color='#ecf0f1', linewidth=0.5, zorder=1)

    # T75 edges (colored)
    drawn_t75 = set()
    for (a, b), info in nodes.items():
        if info['chir'] == 0:
            continue
        for da, db in offsets:
            na, nb = (a+da) % L, (b+db) % L
            ninfo = nodes[(na, nb)]
            if ninfo['chir'] == 0:
                continue
            edge = tuple(sorted(((a,b), (na,nb))))
            if edge in drawn_t75:
                continue
            drawn_t75.add(edge)

            p1 = info['pos']
            p2_raw = ninfo['pos']
            diff = p2_raw - p1
            if np.linalg.norm(diff) < 1.5:
                ax.plot([p1[0], p2_raw[0]], [p1[1], p2_raw[1]],
                        '-', color='#2c3e50', linewidth=1.2, zorder=2)

    # Draw nodes
    for (a, b), info in nodes.items():
        c = info['chir']
        size = 40 if c == 0 else 80
        edge_col = 'none' if c == 0 else '#2c3e50'
        ax.scatter(info['pos'][0], info['pos'][1],
                   s=size, c=colors[c], edgecolors=edge_col,
                   linewidths=0.8, zorder=4)

    # Legend
    legend_elements = [
        Line2D([0], [0], marker='o', color='w', markerfacecolor=colors[1],
               markeredgecolor='#2c3e50', markersize=10, label=labels[1]),
        Line2D([0], [0], marker='o', color='w', markerfacecolor=colors[2],
               markeredgecolor='#2c3e50', markersize=10, label=labels[2]),
        Line2D([0], [0], marker='o', color='w', markerfacecolor=colors[0],
               markeredgecolor='none', markersize=7, label=labels[0]),
        Line2D([0], [0], color='#2c3e50', linewidth=1.2, label='T$_{75}$ edges'),
    ]
    ax.legend(handles=legend_elements, loc='upper left', fontsize=10,
              framealpha=0.9)

    # Annotations
    ax.text(0.98, 0.02,
            f'$L = {L}$,  $n_{{T_{{75}}}} = {2*L**2//3}$,  degree $= 3$,  bipartite',
            transform=ax.transAxes, fontsize=10, ha='right', va='bottom',
            bbox=dict(boxstyle='round,pad=0.3', facecolor='white', alpha=0.8))

    ax.set_aspect('equal')
    ax.set_xlim(-0.5, L * a1[0] + 0.5)
    ax.set_ylim(-0.5, (L-1) * a2[1] + 0.8)
    ax.axis('off')
    ax.set_title('Figure 3: T$_{75}$ subgraph on the Eisenstein torus ($L = 6$)',
                 fontsize=12, pad=10)

    fig.tight_layout()
    fig.savefig('figure3_t75_subgraph.png', dpi=300, bbox_inches='tight')
    fig.savefig('figure3_t75_subgraph.pdf', bbox_inches='tight')
    print('Figure 3 saved.')
    plt.close(fig)


# ── Generate all figures ─────────────────────────────────────────────
if __name__ == '__main__':
    figure1()
    figure2()
    figure3()
    print('All figures generated.')
