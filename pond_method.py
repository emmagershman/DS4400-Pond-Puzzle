"""Helper code for pond_study.ipynb.

PondSolver groups pond reads into species, following brainstorm.md (copied
from pond_solver.ipynb). The functions after it test the method on fresh
ponds and draw the report's figures.
"""
import copy

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from pond import Pond

class PondSolver:
    """Groups pond reads into species, following brainstorm.md."""

    def __init__(self, reads: pd.DataFrame):
        """Step 1: hold the reads, one row per read, one column per position.

        Args:
            reads (pd.DataFrame): (R, read_len) letters A, C, G, T
        """
        self.reads = reads.reset_index(drop=True)
        self.n_reads, self.read_len = self.reads.shape
        self.dist = None                                # step 2
        self.species = {}                               # step 3: id -> [read indices]
        self.read_species = np.full(self.n_reads, -1)   # read index -> species id (-1: none)
        self._next_id = 0
        self.rare = set()                               # step 4.4: ids of rare (one-read) species

    @classmethod
    def from_csv(cls, path: str) -> "PondSolver":
        """Step 1: load R rows of letters from a CSV file."""
        return cls(pd.read_csv(path))

    # ---- step 2 ----------------------------------------------------------
    def compute_distances(self) -> np.ndarray:
        """Step 2: R x R Hamming distances, lower triangle only.

        Entry [r2, r1] with r1 < r2 holds the number of positions where reads
        r1 and r2 differ; the diagonal and upper triangle are NaN.
        """
        letters = self.reads.to_numpy()
        # one-hot encode: (R, read_len * 4); matching letters add 1 to the dot product
        onehot = np.concatenate([(letters == b) for b in 'ACGT'], axis=1).astype(np.float32)
        same = onehot @ onehot.T                        # positions where the reads agree
        full = np.rint(self.read_len - same).astype(float)

        dist = np.full((self.n_reads, self.n_reads), np.nan)
        lower = np.tril_indices(self.n_reads, k=-1)     # row > col, i.e. distinct pairs
        dist[lower] = full[lower]
        self.dist = dist
        return dist

    # ---- step 3 helpers --------------------------------------------------
    def _new_species(self, *read_ids) -> int:
        """Create a species holding read_ids; return its id."""
        sid = self._next_id
        self._next_id += 1
        self.species[sid] = list(read_ids)
        for r in read_ids:
            self.read_species[r] = sid
        return sid

    def _add_to_species(self, sid: int, read_id: int) -> None:
        """Put an uncategorized read into species sid."""
        self.species[sid].append(read_id)
        self.read_species[read_id] = sid

    # ---- step 4.1 --------------------------------------------------------
    def first_pass(self, max_dist: int = 2) -> dict:
        """Step 4.1: group reads using only pairs at distance <= max_dist.

        Case 1: neither read has a species -> new species with both.
        Case 2: exactly one read has a species -> add the other read to it.
        Pairs where both reads already have a species are left for the
        second pass (4.2) and returned in self.deferred_pairs.
        """
        if self.dist is None:
            self.compute_distances()
        # NaN <= max_dist is False, so only lower-triangle entries are found
        rows, cols = np.nonzero(self.dist <= max_dist)
        self.deferred_pairs = []
        for row_id, col_id in zip(rows, cols):
            row_sid = self.read_species[row_id]
            col_sid = self.read_species[col_id]
            if row_sid == -1 and col_sid == -1:          # case 1
                self._new_species(row_id, col_id)
            elif row_sid != -1 and col_sid == -1:        # case 2a
                self._add_to_species(row_sid, col_id)
            elif row_sid == -1 and col_sid != -1:        # case 2b
                self._add_to_species(col_sid, row_id)
            elif row_sid != col_sid:                     # both categorized, different species -> 4.2
                self.deferred_pairs.append((row_id, col_id))
        return self.species

    def within_species_stats(self) -> pd.DataFrame:
        """Step 4.1.3: how spread out the reads of each species are.

        For each species:
            mean_dist, var_dist: mean and variance of the Hamming distances
                between all pairs of its reads
            wcss: within-cluster sum of squares, the sum over its reads of the
                squared Hamming distance to the species consensus (the most
                common letter at each position)
        """
        sym = self.full_dist()
        letters = self.reads.to_numpy()
        rows = []
        for sid, members in self.species.items():
            n = len(members)
            if n > 1:
                d = sym[np.ix_(members, members)][np.triu_indices(n, k=1)]
                mean_d, var_d = d.mean(), d.var()
            else:
                mean_d = var_d = 0.0
            block = letters[members]
            consensus = pd.DataFrame(block).mode().iloc[0].to_numpy()
            wcss = float(((block != consensus).sum(axis=1) ** 2).sum())
            rows.append({'species': sid, 'n_reads': n, 'mean_dist': mean_d,
                         'var_dist': var_d, 'wcss': wcss})
        return (pd.DataFrame(rows).set_index('species')
                .sort_values('n_reads', ascending=False))

    # ---- step 4.2 --------------------------------------------------------
    def full_dist(self) -> np.ndarray:
        """Symmetric R x R distances built from the lower triangle (diagonal NaN)."""
        if self.dist is None:
            self.compute_distances()
        return np.where(np.isnan(self.dist), self.dist.T, self.dist)

    def species_dist(self, a: int, b: int, sym: np.ndarray = None) -> np.ndarray:
        """Step 4.2.1: matrix of distances, reads of species a (rows) x reads of b (columns)."""
        if sym is None:
            sym = self.full_dist()
        return sym[np.ix_(self.species[a], self.species[b])]

    def second_pass(self, max_dist: int = 2) -> pd.DataFrame:
        """Step 4.2: compare pairs of species that have two close reads.

        Candidate pairs: species A and B where some read of A and some read
        of B are within max_dist. For each, build the A x B distance matrix
        (4.2.1) and take its average as the distance between the species
        (4.2.2). Nothing is merged yet.

        Returns:
            pd.DataFrame: one row per candidate pair, sorted by avg_dist:
                species_a, species_b, n_a, n_b (reads in each),
                n_close (cross pairs within max_dist),
                close_frac (n_close / (n_a * n_b)), avg_dist
        """
        # close pairs (lower triangle) whose reads are in two different species
        rows, cols = np.nonzero(self.dist <= max_dist)
        sa, sb = self.read_species[rows], self.read_species[cols]
        cross = (sa != -1) & (sb != -1) & (sa != sb)
        lo, hi = np.minimum(sa[cross], sb[cross]), np.maximum(sa[cross], sb[cross])
        pairs, n_close = np.unique(np.stack([lo, hi], axis=1), axis=0, return_counts=True)

        sym = self.full_dist()
        out = pd.DataFrame([
            {'species_a': a, 'species_b': b,
             'n_a': len(self.species[a]), 'n_b': len(self.species[b]),
             'n_close': n,
             'close_frac': n / (len(self.species[a]) * len(self.species[b])),
             'avg_dist': self.species_dist(a, b, sym).mean()}
            for (a, b), n in zip(pairs, n_close)],
            columns=['species_a', 'species_b', 'n_a', 'n_b', 'n_close', 'close_frac', 'avg_dist'])
        self.species_pairs = out.sort_values('avg_dist', ignore_index=True)
        return self.species_pairs

    # ---- step 4.3 --------------------------------------------------------
    def clone(self) -> "PondSolver":
        """A copy with its own species, sharing the (read-only) reads and distances."""
        other = copy.copy(self)
        other.species = {sid: list(m) for sid, m in self.species.items()}
        other.read_species = self.read_species.copy()
        other.rare = set(self.rare)
        return other

    def _merge(self, keep: int, drop: int) -> None:
        """Move every read of species drop into species keep."""
        self.species[keep] += self.species.pop(drop)
        self.read_species[self.read_species == drop] = keep

    def merge_species(self, x: float, max_dist: int = 2) -> int:
        """Step 4.3: merge species A and B when close_frac > x.

        close_frac is the number of cross pairs (a read of A, a read of B)
        within max_dist, divided by all n_a * n_b cross pairs. Repeats the
        second pass after each round of merges, since a merged species can
        now qualify with another, until no pair qualifies.

        Returns:
            int: merges made
        """
        n_merges = 0
        while True:
            pairs = self.second_pass(max_dist)
            pairs = pairs[pairs['close_frac'] > x]
            if pairs.empty:
                return n_merges
            # union-find over the qualifying pairs, so chains merge in one round
            parent = {}
            def root(s):
                while parent.get(s, s) != s:
                    s = parent[s]
                return s
            for a, b in zip(pairs['species_a'], pairs['species_b']):
                ra, rb = root(a), root(b)
                if ra != rb:
                    keep, drop = (ra, rb) if len(self.species[ra]) >= len(self.species[rb]) else (rb, ra)
                    parent[drop] = keep
                    self._merge(keep, drop)
                    n_merges += 1

    # ---- step 4.4 --------------------------------------------------------
    def attach_ungrouped(self, d: int) -> int:
        """Step 4.4.1: attach each ungrouped read to the first species (lowest
        id) whose closest read is within distance d.

        Ungrouped reads are at least 3 from every grouped read (the first pass
        groups everything within 2), so with d = 3 this means exactly 3; each
        later call catches reads exactly d away (or ones now closer because of
        a read attached in the previous call). The species are taken as they
        stand before this call: reads attached here don't pull in other reads
        until the next call.

        Returns:
            int: reads attached
        """
        lonely = np.flatnonzero(self.read_species == -1)
        sids = sorted(s for s in self.species if s not in self.rare)
        if lonely.size == 0 or not sids:
            return 0
        sym = self.full_dist()
        # closest[i, k]: distance from lonely read i to the closest read of species sids[k]
        closest = np.column_stack([sym[np.ix_(lonely, self.species[s])].min(axis=1)
                                   for s in sids])
        moves = []
        for r, row in zip(lonely, closest):
            hits = np.flatnonzero(row <= d)
            if hits.size:
                moves.append((r, sids[hits[0]]))
        for r, sid in moves:
            self._add_to_species(sid, r)
        return len(moves)

    def rare_species(self) -> int:
        """Every read still ungrouped becomes its own one-read species.

        Only a fallback for 4.4: used when no species exists to attach to.

        Returns:
            int: rare species created
        """
        lonely = np.flatnonzero(self.read_species == -1)
        for r in lonely:
            self.rare.add(self._new_species(r))
        return lonely.size

    def handle_ungrouped(self) -> dict:
        """Step 4.4: attach ungrouped reads at distance 3, then 4, 5, ...
        (4.4.2) until no read is left ungrouped.

        Returns:
            dict: {d: reads attached at distance d} for every d tried (4.4.3)
        """
        attached = {}
        d = 3
        while (self.read_species == -1).any():
            if not any(s not in self.rare for s in self.species) or d > self.read_len:
                self.rare_species()      # nothing to attach to
                break
            attached[d] = self.attach_ungrouped(d)
            d += 1
        self.attached = attached
        return attached

    def solve(self, x: float, later_dists=(3, 4)) -> "PondSolver":
        """Run steps 2 to 4.4 with merge threshold x, then steps 4.5 and 4.6:
        merge again with X = 0, counting cross pairs within each distance in
        later_dists (3, then 4)."""
        if self.dist is None:
            self.compute_distances()
        self.first_pass()
        self.merge_species(x)
        self.handle_ungrouped()
        for d in later_dists:
            self.merge_species(0, max_dist=d)
        return self

    # ---- reporting -------------------------------------------------------
    def labels(self) -> np.ndarray:
        """One label per read: its species id, or a unique negative id if it has none."""
        label = self.read_species.copy()
        unassigned = label == -1
        label[unassigned] = -1 - np.arange(unassigned.sum())
        return label

    def summary(self) -> pd.DataFrame:
        """Species sizes and read fractions, largest first."""
        sizes = pd.Series({sid: len(m) for sid, m in self.species.items()}, name='n_reads')
        out = sizes.sort_values(ascending=False).to_frame()
        out['fraction'] = out['n_reads'] / self.n_reads
        out.index.name = 'species'
        return out

# ---- testing on fresh ponds ---------------------------------------------
def test_ponds(seeds, x: float = 0) -> tuple:
    """Run the full method (steps 2 to 4.6) on each fresh pond and score it.

    Only pond.reads goes into the method; the truth is used only to score.

    Returns:
        ponds (pd.DataFrame): one row per pond: n_species, n_groups,
            n_found, n_extra
        species (pd.DataFrame): one row per real species: seed, reads
            (its read count), found (bool)
    """
    pond_rows, species_rows = [], []
    for seed in seeds:
        pond = Pond(seed=seed)
        score = pond.evaluate(PondSolver(pond.reads).solve(x).labels())
        pond_rows.append({'seed': seed, **{k: score[k] for k in
                          ['n_species', 'n_groups', 'n_found', 'n_extra']}})
        species_rows += [{'seed': seed, 'reads': r, 'found': f} for r, f
                         in zip(score['species_reads'], score['species_found'])]
    return pd.DataFrame(pond_rows), pd.DataFrame(species_rows)


def _thin(pond: Pond, sp: int, k: int, rng) -> Pond:
    """Copy of pond in which species sp keeps only k of its reads (chosen at random)."""
    reads_sp = np.flatnonzero(pond._species == sp)
    drop = rng.choice(reads_sp, reads_sp.size - k, replace=False)
    keep = np.setdiff1d(np.arange(pond.n_reads), drop)
    thin = copy.copy(pond)
    thin.reads = pond.reads.iloc[keep].reset_index(drop=True)
    thin._species = pond._species[keep]
    thin.n_reads = keep.size
    return thin


def rarity_test(seeds, ks, x: float = 0, min_reads: int = 20) -> pd.DataFrame:
    """How rare can a species be and still be found?

    In each fresh pond, pick one species at random (among those with at
    least min_reads reads) and throw away all but k of its reads, for each
    k in ks. The truth only picks which reads to throw away and scores the
    result; the method sees only the remaining reads.

    Returns:
        pd.DataFrame: one row per (seed, k): found (bool)
    """
    rows = []
    for seed in seeds:
        pond = Pond(seed=seed)
        rng = np.random.default_rng(seed)
        sizes = np.bincount(pond._species)
        sp = rng.choice(np.flatnonzero(sizes >= min_reads))
        for k in ks:
            thin = _thin(pond, sp, k, rng)
            score = thin.evaluate(PondSolver(thin.reads).solve(x).labels())
            idx = np.searchsorted(np.unique(thin._species), sp)
            rows.append({'seed': seed, 'k': k, 'found': bool(score['species_found'][idx])})
    return pd.DataFrame(rows)


# ---- figures ----------------------------------------------------------------
BLUE, GRAY, TEXT, MUTED, GRID = '#257de0', '#b0b0b0', '#191919', '#666666', '#e6e6e6'


def _style(ax, title, xlabel, ylabel=None):
    ax.set_title(title, loc='left', color=TEXT, fontsize=11)
    ax.set_xlabel(xlabel, color=MUTED, fontsize=9)
    if ylabel:
        ax.set_ylabel(ylabel, color=MUTED, fontsize=9)
    ax.grid(axis='y', color=GRID, lw=0.8)
    ax.set_axisbelow(True)
    ax.tick_params(colors=MUTED, labelsize=9, length=0)
    for side in ['top', 'right', 'left']:
        ax.spines[side].set_visible(False)
    ax.spines['bottom'].set_color(GRID)


def plot_jar(summary: pd.DataFrame):
    """Bar chart: share of the jar's reads in each species found, largest first."""
    fig, ax = plt.subplots(figsize=(8, 3.2))
    pct = 100 * summary['fraction'].to_numpy()
    pos = np.arange(1, len(pct) + 1)
    ax.bar(pos, pct, color=BLUE, width=0.7)
    for p, v, n in zip(pos, pct, summary['n_reads']):
        ax.text(p, v + 0.6, f'{v:.1f}%', ha='center', color=TEXT, fontsize=8)
    ax.set_xticks(pos)
    _style(ax, f'pond_reads.csv: {len(pct)} species', 'species (largest first)',
           '% of the 2000 reads')
    fig.tight_layout()


def accuracy_table(ponds: pd.DataFrame) -> pd.DataFrame:
    """Summary of the fresh-pond test, one row per measure."""
    n, found, real = len(ponds), ponds['n_found'].sum(), ponds['n_species'].sum()
    right = (ponds['n_groups'] == ponds['n_species']).sum()
    perfect = ((ponds['n_found'] == ponds['n_species']) & (ponds['n_extra'] == 0)).sum()
    rows = {
        'Real species found': f'{found} of {real} ({found / real:.1%})',
        'Groups per pond': f"{ponds['n_groups'].mean():.2f} (true species: "
                           f"{ponds['n_species'].mean():.2f})",
        "Groups that aren't a real species (n_extra)":
            f"{ponds['n_extra'].sum()} in {n} ponds ({ponds['n_extra'].mean():.3f} per pond)",
        'Ponds with the right count': f'{right} of {n} ({right / n:.1%})',
        'Perfect ponds (all found, no extra)': f'{perfect} of {n} ({perfect / n:.1%})',
    }
    return pd.DataFrame({'result': rows}).rename_axis(f'{n} fresh ponds')


def plot_accuracy(ponds: pd.DataFrame):
    """Left: our count minus the true count for every fresh pond (one dot per seed).
    Right: the same differences tallied."""
    diff = ponds['n_groups'] - ponds['n_species']
    off = diff != 0
    fig, axes = plt.subplots(1, 2, figsize=(11, 3.5), width_ratios=[3, 1], sharey=True)
    ax = axes[0]
    ax.scatter(ponds['seed'][~off], diff[~off], s=14, color=BLUE, zorder=3)
    ax.scatter(ponds['seed'][off], diff[off], s=40, color=GRAY, edgecolor=TEXT,
               lw=0.8, zorder=3)
    for seed, d in zip(ponds['seed'][off], diff[off]):
        ax.annotate(f'seed {seed}', (seed, d), xytext=(5, 4 if d > 0 else -11),
                    textcoords='offset points', color=TEXT, fontsize=8)
    _style(ax, f'Our count minus the true count, each dot one fresh pond ({len(ponds)} seeds)',
           'pond seed', 'our count minus true count')

    tally = diff.value_counts().reindex(range(-2, 3), fill_value=0)
    axes[1].barh(tally.index, tally.values, height=0.6,
                 color=[BLUE if d == 0 else GRAY for d in tally.index])
    for d, n in tally.items():
        if n:
            axes[1].text(n, d, f' {n}', va='center', color=TEXT, fontsize=9)
    axes[1].set_xlim(0, tally.max() * 1.25)
    _style(axes[1], 'Ponds', 'ponds')
    axes[1].grid(False)
    axes[0].set_yticks(range(-2, 3))
    axes[0].set_ylim(-2.5, 2.5)
    fig.tight_layout()


def plot_rarity(rarity: pd.DataFrame, reliable: float = .9):
    """Share of trials in which a species cut down to k reads was still found,
    with 95% Wilson intervals; marks the smallest k found at least `reliable`."""
    g = rarity.groupby('k')['found'].agg(['mean', 'size'])
    z, p, n = 1.96, g['mean'], g['size']
    mid = (p + z**2 / (2 * n)) / (1 + z**2 / n)
    half = z * np.sqrt(p * (1 - p) / n + z**2 / (4 * n**2)) / (1 + z**2 / n)
    fig, ax = plt.subplots(figsize=(8, 3.8))
    ax.axhline(100 * reliable, color=MUTED, ls='--', lw=1, zorder=1)
    ax.text(g.index.max(), 100 * reliable - 2, f'reliably found ({reliable:.0%})',
            ha='right', va='top', color=MUTED, fontsize=8)
    ax.errorbar(g.index, 100 * p, yerr=[100 * (p - mid + half), 100 * (mid + half - p)],
                color=BLUE, lw=2, marker='o', ms=7, mec='white', mew=1.5,
                ecolor=GRID, elinewidth=3, capsize=0, zorder=3)
    for k, v in p.items():
        ax.annotate(f'{100 * v:.0f}%', (k, 100 * v), xytext=(-12, 6),
                    textcoords='offset points', ha='center', color=TEXT, fontsize=8)
    ok = p[p >= reliable]
    if len(ok):
        k0 = ok.index.min()
        ax.annotate(f'{k0} reads ({k0 / 2000:.2%} of the jar)', (k0, 100 * p[k0]),
                    xytext=(10, -40), textcoords='offset points', color=TEXT, fontsize=9,
                    arrowprops=dict(arrowstyle='-', color=MUTED, lw=.8))
    ax.set_ylim(-3, 110)
    ax.set_xticks(g.index)
    _style(ax, f'How rare can a species be? ({n.iloc[0]} ponds per point, 95% intervals)',
           'reads the species has (of 2000)', '% of trials found')
    fig.tight_layout()


def assign_distances(solver: PondSolver) -> pd.DataFrame:
    """Reads assigned to a species at each distance, for a solved PondSolver.

    First pass (step 4.1): a read joins a species because another read is at
    most 2 letters away, so it is counted at the distance to its nearest
    read (0, 1 or 2). Step 4.4: each leftover read is counted at the
    distance at which it was attached (3, 4, ...).

    Returns:
        pd.DataFrame: index distance; columns reads, step
    """
    nearest = np.nanmin(solver.full_dist(), axis=1)
    first = pd.Series(nearest[nearest <= 2]).value_counts()
    first = first.reindex(range(3), fill_value=0)
    out = pd.concat([pd.DataFrame({'reads': first, 'step': 'first pass'}),
                     pd.DataFrame({'reads': pd.Series(solver.attached),
                                   'step': 'attached to nearest species'})])
    out.index = out.index.astype(int)
    out.index.name = 'distance'
    assert out['reads'].sum() == solver.n_reads, 'every read should be counted once'
    return out


def plot_assign_distances(solver: PondSolver):
    """Bar chart: reads assigned to a species at each distance (letters apart)."""
    d = assign_distances(solver)
    fig, ax = plt.subplots(figsize=(8, 3.5))
    for (step, part), color in zip(d.groupby('step', sort=False), [BLUE, '#e07a25']):
        ax.bar(part.index, part['reads'], width=0.7, color=color, label=step)
    for dist, n in d['reads'].items():
        ax.text(dist, n, f'{n}', ha='center', va='bottom', color=TEXT, fontsize=9)
    ax.set_xticks(d.index)
    ax.legend(frameon=False, fontsize=9, labelcolor=TEXT)
    _style(ax, 'Distance at which each read joined its species',
           'letters from the closest read already in the species', 'reads')
    fig.tight_layout()


def plot_species_found(species: pd.DataFrame):
    """Every real species in the fresh ponds, placed by its read count:
    found (top row) or missed (bottom row). The smallest found is marked."""
    rng = np.random.default_rng(0)                     # vertical jitter only
    fig, ax = plt.subplots(figsize=(10, 3.2))
    for found, y, color, size in [(True, 1, BLUE, 10), (False, 0, GRAY, 40)]:
        part = species[species['found'] == found]
        ax.scatter(part['reads'], y + rng.uniform(-.25, .25, len(part)), s=size,
                   color=color, alpha=.5 if found else 1,
                   edgecolor='none' if found else TEXT, lw=.8, zorder=3)
    found = species[species['found']]
    least = found[found['reads'] == found['reads'].min()]
    ax.axvline(least['reads'].iloc[0], color=GRID, ls='--', lw=1, zorder=1)
    ax.scatter(least['reads'], [0.85, 1.15][:len(least)], s=45, color=BLUE,
               edgecolor=TEXT, lw=.8, zorder=4)
    ax.annotate(f"smallest species found: {least['reads'].iloc[0]} reads\n"
                f"(ponds {', '.join(map(str, least['seed']))})",
                (least['reads'].iloc[0], 1.3), xytext=(8, 0), textcoords='offset points',
                color=TEXT, fontsize=9, va='bottom')
    for _, row in species[~species['found']].iterrows():
        ax.annotate(f"{row['reads']} reads (pond {row['seed']})", (row['reads'], 0),
                    xytext=(8, -12), textcoords='offset points', color=TEXT, fontsize=8)
    ax.set_xscale('log')
    ax.set_xticks([1, 3, 10, 30, 100, 300, 1000])
    ax.set_xticklabels([1, 3, 10, 30, 100, 300, 1000])
    ax.set_yticks([0, 1])
    ax.set_yticklabels([f"missed ({(~species['found']).sum()})",
                        f"found ({species['found'].sum()})"])
    ax.set_ylim(-.6, 1.9)
    _style(ax, f"Every species in {species['seed'].nunique()} fresh ponds, by its read count",
           'reads the species has (of 2000, log scale)')
    ax.grid(False)
    fig.tight_layout()
