# %% [markdown]
# # Fly-eye spectroscopy: how insects see the chemistry of colour
#
# A molecule's colour is set by its chemistry (conjugated π systems, chromophores), but *which* eye sees that colour
# depends on biology (the photoreceptor opsins). This notebook passes **measured absorption spectra of real plant
# pigments and dyes** through three visual systems:
#
# | Eye | Receptors (λmax) |
# |---|---|
# | Fruit fly *Drosophila* | Rh3 345 nm (UV), Rh4 375 nm (UV), Rh5 437 nm, Rh1 478 nm (+UV sensitiser), Rh6 508 nm |
# | Honeybee (pollinator reference) | UV 344 nm, blue 436 nm, green 544 nm |
# | Human | S, M, L cones (Stockman & Sharpe 2° fundamentals, CVRL) |
#
# **Questions**
# 1. **Chemistry → colour → who sees it:** how does conjugation length shift the absorption band, and where does a
#    molecule become visible to flies but not to us?
# 2. **Insect-only colours:** which natural pigments (flavonoids, carotenoids, betaxanthins, chlorophylls) look
#    different to flies than to humans? Which pairs are *metamers* for one species but not the other?
# 3. **The fly as a spectrometer:** how well can 5 fly receptors (vs 3 human cones) recover a molecule's absorption band?
# 4. **Are fly opsins tuned to plant pigments?** Compare the real opsin set with 1,000 random 5-opsin eyes.
#
# **Data:** PhotochemCAD spectral databases (Taniguchi & Lindsey) · CVRL colour-matching and cone data ·
# NREL solar spectra (via PhotochemCAD) · PubChem structures.
# **Model:** Govardovskii opsin templates, von Kries adaptation, receptor-noise-limited (RNL) colour distance
# (Vorobyev & Osorio 1998).

# %%
# 1) Setup + data: PhotochemCAD spectra (plant pigments + dyes), solar spectra, CVRL colour data
import os, sys, re, zipfile, urllib.request, urllib.parse, json, time, glob, subprocess
import numpy as np, pandas as pd
import matplotlib.pyplot as plt

IN_COLAB = "google.colab" in sys.modules
ROOT = "/content/fly-eye-spectroscopy" if IN_COLAB else os.path.abspath(".")
DATA, FIG = f"{ROOT}/data", f"{ROOT}/figures"
for d in (DATA, FIG):
    os.makedirs(d, exist_ok=True)
WL = np.arange(300, 701, 1.0)                         # analysis grid (nm)


def fetch(url, dest):
    if not os.path.exists(dest):
        req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
        with urllib.request.urlopen(req, timeout=120) as r, open(dest, "wb") as f:
            f.write(r.read())
    return dest


PCAD = "https://www.photochemcad.com/downloads/windows/"
SETS = ["Flavonoids", "Carotenoids", "Betaxanthins", "Natural Chlorophylls", "Solar Spectra", "PhotochemCAD 3.1"]
for s in SETS:
    fetch(PCAD + urllib.parse.quote(s) + ".zip", f"{DATA}/{s.replace(' ', '_')}.zip")


def read_xy(raw):
    """Two-column text spectrum -> sorted (n, 2) array. Header lines are skipped; only text is read."""
    vals = []
    for line in raw.decode("latin-1").splitlines():
        p = line.replace(",", ".").split()
        if len(p) >= 2:
            try:
                vals.append((float(p[0]), float(p[1])))
            except ValueError:
                pass
    a = np.array(vals) if vals else np.zeros((0, 2))
    return a[np.argsort(a[:, 0])] if len(a) else a


def parse_name(group, base):
    """(pigment name, CAS or '', condition note) from each database's file naming scheme."""
    b = base[:-len(".abs.txt")]
    if group == "Flavonoids":                      # FL001 [1] 493-08-3, Chromane [C]
        m = re.match(r"^\w+\s*\[\d+\]\s*([^,]*),\s*(.*?)\s*(\[[A-Z]\])?$", b)
        return (m[2], m[1].strip(), "") if m else (b, "", "")
    if group == "Common Compounds":                # A01_71-43-2_Benzene
        p = b.split("_", 2)
        return (p[2], p[1], "") if len(p) == 3 else (b, "", "")
    if group == "Carotenoids":                     # 3'-Hydroxyechinenone [2Me-THF, rt]
        m = re.match(r"^(.*?)\s*\[(.*)\]$", b)
        return (m[1], "", m[2]) if m else (b, "", "")
    if group == "Natural Chlorophylls":            # CHL001_Chl a, Ace (Jeffrey, 1997)
        m = re.match(r"^\w+?_(.*?),\s*(.*)$", b)
        return (m[1], "", m[2]) if m else (b, "", "")
    return (b, "", "")                             # Betaxanthins: Ala-Bx (betaxanthin of alanine)


rows, spectra = [], {}
for s in SETS:
    if s == "Solar Spectra":
        continue
    z = zipfile.ZipFile(f"{DATA}/{s.replace(' ', '_')}.zip")
    for n in z.namelist():
        base = os.path.basename(n)
        if not base.lower().endswith(".abs.txt"):
            continue
        group = "Common Compounds" if s == "PhotochemCAD 3.1" else s
        name, cas, cond = parse_name(group, base)
        a = read_xy(z.read(n))
        if len(a) < 20 or a[:, 1].max() <= 0:
            continue
        key = f"{group}|{base}"
        spectra[key] = a
        rows.append(dict(key=key, group=group, name=name, cas=cas, cond=cond,
                         wl_min=a[0, 0], wl_max=a[-1, 0], lam_peak=a[np.argmax(a[:, 1]), 0]))
allc = pd.DataFrame(rows)

# One spectrum per pigment: prefer room-temperature (non-77 K) conditions, then the widest wavelength coverage
allc["cold"] = allc.cond.str.contains("77", na=False)
allc["span"] = allc.wl_max - allc.wl_min
cmp = (allc.sort_values(["cold", "span"], ascending=[True, False])
           .drop_duplicates(["group", "name"]).set_index("key"))
cmp["covers_uv"], cmp["covers_red"] = cmp.wl_min <= 305, cmp.wl_max >= 650
print(f"{len(allc)} spectra read -> {len(cmp)} unique compounds")
print(cmp.groupby("group").agg(n=("name", "size"), with_CAS=("cas", lambda c: (c != "").sum()),
                               covers_300nm=("covers_uv", "sum"), covers_650nm=("covers_red", "sum")).to_string())

# CVRL: CIE 1931 2° colour matching functions + Stockman & Sharpe 2° cone fundamentals (linear energy)
fetch("http://www.cvrl.org/database/data/cmfs/ciexyz31_1.csv", f"{DATA}/ciexyz31_1.csv")
fetch("http://www.cvrl.org/database/data/cones/linss2_10e_1.csv", f"{DATA}/linss2_10e_1.csv")
zs = zipfile.ZipFile(f"{DATA}/Solar_Spectra.zip")
solar_files = sorted(n for n in zs.namelist() if n.lower().endswith(".els.txt"))

# %%
# 2) Eyes, light and colour distance
from scipy.signal import find_peaks
# --- illuminant: measured midday sunlight (NREL Golden, CO; PhotochemCAD "Solar Spectra") ---
sun_name = [n for n in solar_files if "Golden 1200 July 28" in n][0]
sun = read_xy(zs.read(sun_name))
I = np.clip(np.interp(WL, sun[:, 0], sun[:, 1]), 0, None)


def govardovskii(lmax, wl=WL):
    """Opsin template (Govardovskii et al. 2000, A1 alpha + beta band), peak-normalised."""
    x = lmax / wl
    a = 0.8795 + 0.0459 * np.exp(-((lmax - 300) ** 2) / 11940)
    alpha = 1 / (np.exp(69.7 * (a - x)) + np.exp(28 * (0.922 - x)) + np.exp(-14.9 * (1.104 - x)) + 0.674)
    lb, bb = 189 + 0.315 * lmax, -40.5 + 0.195 * lmax
    s = alpha + 0.26 * np.exp(-((wl - lb) / bb) ** 2)
    return s / s.max()


def rh1_with_sensitiser():
    """R1-6 (Rh1, 478 nm) plus the UV-sensitising pigment peak (~355 nm); amplitude approximate."""
    s = govardovskii(478) + 0.9 * np.exp(-((WL - 355) / 22) ** 2)
    return s / s.max()


cie = pd.read_csv(f"{DATA}/ciexyz31_1.csv", header=None, names=["wl", "x", "y", "z"])
cones = pd.read_csv(f"{DATA}/linss2_10e_1.csv", header=None, names=["wl", "L", "M", "S"]).fillna(0)


def cvrl(col, df):
    """Human cone fundamental on the analysis grid; zero below 390 nm (the lens absorbs UV)."""
    return np.interp(WL, df.wl, df[col], left=0, right=0)


EYES = {
    "fly": dict(names=["Rh3", "Rh4", "Rh5", "Rh1", "Rh6"],
                S=np.stack([govardovskii(345), govardovskii(375), govardovskii(437), rh1_with_sensitiser(),
                            govardovskii(508)])),
    "fly (Rh6 600 nm)": dict(names=["Rh3", "Rh4", "Rh5", "Rh1", "Rh6*"],
                             S=np.stack([govardovskii(345), govardovskii(375), govardovskii(437),
                                         rh1_with_sensitiser(), govardovskii(600)])),
    "bee": dict(names=["UV", "B", "G"], S=np.stack([govardovskii(344), govardovskii(436), govardovskii(544)])),
    "human": dict(names=["S", "M", "L"], S=np.stack([cvrl("S", cones), cvrl("M", cones), cvrl("L", cones)])),
}
OMEGA = 0.05     # receptor noise (Weber fraction), same for every receptor of every eye


def sample_absorbance(key, lo=300, hi=700):
    """Each compound as a solution whose strongest band in sunlight's range (300-700 nm) has absorbance 1.

    A band is a peak at least 2 % as strong as the compound's strongest band, so baseline noise does not count.
    This compares flavonoids at their own UV-A band rather than at their much stronger band near 210 nm, which
    sunlight and eyes never reach. Compounds with no band in that range absorb only in the deep UV: they keep their
    strongest band at absorbance 1, so only its edge reaches into sunlight. Returns the absorbance on the analysis
    grid and the position of the band used (NaN if none)."""
    a = spectra[key]
    top = a[:, 1].max()
    y = np.convolve(np.pad(a[:, 1] / top, 2, mode="edge"), np.ones(5) / 5, mode="valid")
    pk, _ = find_peaks(y, prominence=0.02)
    pk = [p for p in pk if lo <= a[p, 0] <= hi]
    best = max(pk, key=lambda p: y[p]) if pk else None
    A = a[:, 1] / (top * y[best] if pk else top)
    out = np.interp(WL, a[:, 0], A)                    # below the measured range: edge value held (flag covers_uv)
    if A[-1] < 0.05:
        out[WL > a[-1, 0]] = 0.0                       # measured until the band ended -> no absorption beyond
    return np.clip(out, 0, None), (a[best, 0] if pk else np.nan)


keys = cmp.index.tolist()
ABS, band_nm = zip(*[sample_absorbance(k) for k in keys])
ABS = np.stack(ABS)                                     # (compounds, wavelengths)
cmp["band_used_nm"] = band_nm
T = 10 ** (-ABS)


def catches(S, Tm=T):
    """von Kries-adapted quantum catch relative to the bare light."""
    return (Tm * I) @ S.T / (I @ S.T)


def rnl(df, e):
    """Generalised receptor-noise-limited distance (chromatic part only) for any number of receptors."""
    e = np.full(df.shape[-1], e) if np.isscalar(e) else np.asarray(e)
    Si = np.diag(1 / e ** 2)
    one = np.ones(len(e))
    W = Si - np.outer(Si @ one, one @ Si) / (one @ Si @ one)
    return np.sqrt(np.clip(np.einsum("...i,ij,...j->...", df, W, df), 0, None))


Q = {eye: catches(d["S"]) for eye, d in EYES.items()}
F = {eye: np.log(np.clip(q, 1e-6, None)) for eye, q in Q.items()}
for eye in EYES:
    cmp[f"dS_{eye}"] = rnl(F[eye], OMEGA)               # colour distance from the white background, in JNDs

# --- how each eye "sees" it: human sRGB, insect false colour (UV -> blue, blue -> green, green -> red) ---
M_XYZ2RGB = np.array([[3.2406, -1.5372, -0.4986], [-0.9689, 1.8758, 0.0415], [0.0557, -0.2040, 1.0570]])
CMF = np.stack([np.interp(WL, cie.wl, cie[c], left=0, right=0) for c in "xyz"])


def gamma(x):
    x = np.clip(x, 0, 1)
    return np.where(x <= 0.0031308, 12.92 * x, 1.055 * x ** (1 / 2.4) - 0.055)


def srgb(Tm):
    """sRGB of the transmitted light, white-balanced to the sunlight."""
    return gamma(((Tm * I) @ CMF.T) @ M_XYZ2RGB.T / ((I @ CMF.T) @ M_XYZ2RGB.T))


def fly_false_colour(q):
    return gamma(np.column_stack([q[:, 4], q[:, 2], q[:, [0, 1]].mean(1)]))


RGB_human, RGB_fly = srgb(T), fly_false_colour(Q["fly"])
print(f"Illuminant: {os.path.basename(sun_name)}  |  noise ω = {OMEGA}")
has_band = cmp.band_used_nm.notna()
print(f"{has_band.sum()} of {len(cmp)} compounds have a band between 300 and 700 nm and are scaled by it; the other "
      f"{(~has_band).sum()} absorb only in the deep UV and keep their strongest band at absorbance 1")
print(pd.crosstab(cmp.group, has_band.rename("band at 300-700 nm")).to_string())
print(cmp.groupby("group")[["dS_fly", "dS_bee", "dS_human"]].median().round(1).to_string())

# %%
# 3) Chemistry: structure -> conjugation -> lowest-energy absorption band -> who can see it
try:
    import rdkit
except ImportError:
    subprocess.run([sys.executable, "-m", "pip", "install", "-q", "rdkit"], check=True)
from rdkit import Chem, RDLogger
from scipy.stats import spearmanr
from concurrent.futures import ThreadPoolExecutor
RDLogger.DisableLog("rdApp.*")


def pubchem_query(row):
    """CAS number if the database gives one, else the (cleaned) pigment name."""
    n = re.sub(r"^BChl\b", "Bacteriochlorophyll", row["name"])
    n = re.sub(r"^Chl\b", "Chlorophyll", n)
    return row["cas"] if row["cas"] else n


PUG = "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/{}/property/{}/JSON"


def pubchem_smiles(q):
    for prop in ("SMILES", "IsomericSMILES"):
        try:
            req = urllib.request.Request(PUG.format(urllib.parse.quote(q, safe=""), prop),
                                         headers={"User-Agent": "Mozilla/5.0"})
            with urllib.request.urlopen(req, timeout=30) as r:
                p = json.load(r)["PropertyTable"]["Properties"][0]
                return p.get("SMILES") or p.get("IsomericSMILES")
        except Exception:
            time.sleep(0.25)
    return None


cache = f"{DATA}/pubchem_smiles.csv"                    # cached, so PubChem is queried only once
queries = cmp.apply(pubchem_query, axis=1)
done = pd.read_csv(cache, index_col=0)["smiles"].to_dict() if os.path.exists(cache) else {}
todo = [q for q in queries.unique() if q not in done]


def throttled(q):
    time.sleep(0.3)                                     # stay well under PubChem's 5 requests/s
    return q, pubchem_smiles(q)


with ThreadPoolExecutor(4) as ex:
    for q, smi in ex.map(throttled, todo):
        done[q] = smi
pd.Series(done, name="smiles").to_csv(cache)
cmp["smiles"] = queries.map(done)


def conj_size(smi):
    """Number of atoms in the largest conjugated pi system (atoms joined by conjugated bonds)."""
    m = Chem.MolFromSmiles(smi) if isinstance(smi, str) else None
    if m is None:
        return np.nan
    adj = {}
    for b in m.GetBonds():
        if b.GetIsConjugated():
            i, j = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
            adj.setdefault(i, set()).add(j)
            adj.setdefault(j, set()).add(i)
    seen, best = set(), 0
    for s0 in adj:
        if s0 in seen:
            continue
        stack, comp = [s0], 0
        seen.add(s0)
        while stack:
            v = stack.pop()
            comp += 1
            for w in adj[v]:
                if w not in seen:
                    seen.add(w)
                    stack.append(w)
        best = max(best, comp)
    return best


def lam_long(key):
    """Lowest-energy band: the reddest peak (>= 280 nm) that is at least 10 % of the strongest band."""
    a = spectra[key]
    y = np.convolve(a[:, 1] / a[:, 1].max(), np.ones(5) / 5, mode="same")
    pk, _ = find_peaks(y, prominence=0.03)
    pk = [p for p in pk if a[p, 0] >= 280 and y[p] >= 0.10]
    return a[max(pk, key=lambda p: a[p, 0]), 0] if pk else np.nan


cmp["conj_atoms"] = cmp.smiles.map(conj_size)
cmp["lam_long"] = [lam_long(k) for k in cmp.index]

# visibility classes: 1 JND = just-noticeable difference against the white background
vis_f, vis_h = cmp.dS_fly >= 1, cmp.dS_human >= 1
cmp["visible_to"] = np.select([vis_f & vis_h, vis_f & ~vis_h, ~vis_f & vis_h],
                              ["both", "fly only", "human only"], "neither")

print("Structures found:", cmp.smiles.notna().sum(), "/", len(cmp))
print(pd.crosstab(cmp.group, cmp.visible_to).to_string())
ok = cmp.dropna(subset=["conj_atoms", "lam_long"])
r = spearmanr(ok.conj_atoms, ok.lam_long)
print(f"\nConjugated atoms vs lowest-energy band: Spearman rho = {r.correlation:.2f} (n = {len(ok)}, p = {r.pvalue:.1e})")
fo = cmp[cmp.visible_to == "fly only"]
print("'Fly only' compounds, lowest-energy band (nm):",
      fo.lam_long.describe()[["count", "25%", "50%", "75%"]].round(0).to_dict())

# %%
# 4) Biology: (a) metamers, (b) the eye as a spectrometer, (c) are fly opsins tuned to plant pigments?
from sklearn.neighbors import KNeighborsRegressor
from sklearn.model_selection import cross_val_predict, KFold
from sklearn.preprocessing import StandardScaler
from sklearn.pipeline import make_pipeline
rng = np.random.default_rng(0)


def pairwise_rnl(Fm, e=OMEGA):
    iu = np.triu_indices(len(Fm), 1)
    return rnl(Fm[iu[0]] - Fm[iu[1]], e), iu


# (a) metamers among all compounds visible to at least one eye
vis = np.where(cmp.visible_to.values != "neither")[0]
dH, iu = pairwise_rnl(F["human"][vis])
dF, _ = pairwise_rnl(F["fly"][vis])
same_h_diff_f = (dH < 1) & (dF >= 3)            # identical to us, clearly different to a fly
same_f_diff_h = (dF < 1) & (dH >= 3)            # identical to a fly, clearly different to us
hv = cmp.dS_human.values[vis] >= 1
true_met = same_h_diff_f & hv[iu[0]] & hv[iu[1]]     # both compounds coloured for humans
print(f"(a) {len(dH):,} pairs of visible compounds")
print(f"    same to humans, different to flies (ΔS_h<1, ΔS_f≥3): {same_h_diff_f.sum():,}"
      f"  (both coloured for humans: {true_met.sum():,})")
print(f"    same to flies, different to humans (ΔS_f<1, ΔS_h≥3): {same_f_diff_h.sum():,}")

# (b) recover the lowest-energy band (300-650 nm, full UV coverage) from receptor signals
sel = (cmp.lam_long.between(300, 650) & cmp.covers_uv).values
y = cmp.lam_long.values[sel]
dec = {}
for eye in ["fly", "fly (Rh6 600 nm)", "bee", "human"]:
    pred = cross_val_predict(make_pipeline(StandardScaler(), KNeighborsRegressor(5, weights="distance")),
                             F[eye][sel], y, cv=KFold(5, shuffle=True, random_state=0))
    err = np.abs(pred - y)
    dec[eye] = dict(MAE_all=err.mean(), MAE_UV_300_400=err[y < 400].mean(), MAE_vis_400_650=err[y >= 400].mean())
dec = pd.DataFrame(dec).T.round(1)
print(f"\n(b) band recovery, 5-fold CV k-NN (n = {sel.sum()}; UV {np.sum(y < 400)}, visible {np.sum(y >= 400)})"
      " (mean absolute error, nm)")
print(dec.to_string())

# (c) real opsins vs random eyes: median colour difference between plant pigments
plant = cmp.group.isin(["Flavonoids", "Carotenoids", "Betaxanthins", "Natural Chlorophylls"]).values
Tp = T[plant]


def eye_score(lmaxes):
    S = np.stack([govardovskii(l) for l in lmaxes])
    d, _ = pairwise_rnl(np.log(np.clip(catches(S, Tp), 1e-6, None)))
    return np.median(d)


def random_eye(n, lo=300, hi=620, gap=15):
    while True:
        l = np.sort(rng.uniform(lo, hi, n))
        if np.all(np.diff(l) >= gap):
            return l


s_fly, s_bee = eye_score([345, 375, 437, 478, 508]), eye_score([344, 436, 544])
s_fly600 = eye_score([345, 375, 437, 478, 600])
null5 = np.array([eye_score(random_eye(5)) for _ in range(1000)])
null3 = np.array([eye_score(random_eye(3)) for _ in range(1000)])
pct5, pct3, pct600 = [(null < s).mean() * 100 for null, s in [(null5, s_fly), (null3, s_bee), (null5, s_fly600)]]
print(f"\n(c) {plant.sum()} plant pigments | median pairwise ΔS: fly {s_fly:.2f} (percentile {pct5:.1f}), "
      f"fly with Rh6 at 600 nm {s_fly600:.2f} ({pct600:.1f}), bee {s_bee:.2f} (percentile {pct3:.1f} of random 3-opsin eyes)")

# %%
# 5) Figures: (1) hero "human vs fly view", (2) chemistry map, (3) biology panels
from matplotlib.patches import Wedge
INK, INK2, GRID = "#1a1a1a", "#666666", "#e7e7e7"
C_FLY, C_HUM, C_BOTH, C_NONE = "#257de0", "#f47230", "#00b894", "#b4b2a9"
plt.rcParams.update({"font.size": 10, "axes.edgecolor": "#c2c2c2", "axes.labelcolor": INK2,
                     "xtick.color": INK2, "ytick.color": INK2, "figure.dpi": 60})   # small on-screen previews


def clean_axes(ax, grid_y=True):
    for sp in ["top", "right"]:
        ax.spines[sp].set_visible(False)
    if grid_y:
        ax.grid(axis="y", color=GRID, lw=0.8)
        ax.set_axisbelow(True)


def pick(name, group=None):
    m = cmp[(cmp.name == name) & ((cmp.group == group) if group else True)]
    return m.index[0] if len(m) else None


idx = {k: i for i, k in enumerate(keys)}

# ---------- (1) hero: each molecule as a split disc, left = human view, right = fly view ----------
hero = [("Quercetin", "Flavonoids"), ("Kaempferol", "Flavonoids"), ("Luteolin", "Flavonoids"), ("Rutin", "Flavonoids"),
        ("all_trans-Retinal", None), ("Anthracene", None), ("Lycopene", "Carotenoids"), ("Lutein", "Carotenoids"),
        ("Gln-Bx", "Betaxanthins"), ("Curcumin", None), ("Chl b", "Natural Chlorophylls"),
        ("Biliverdin_dimethyl_ester", None), ("Methylene_blue", None), ("Malachite_Green", None)]
hero = [(pick(n, g), n) for n, g in hero if pick(n, g)]
pretty = {"all_trans-Retinal": "Retinal (all-trans)", "Gln-Bx": "Vulgaxanthin I", "Chl b": "Chlorophyll b",
          "Biliverdin_dimethyl_ester": "Biliverdin DME", "Methylene_blue": "Methylene blue",
          "Malachite_Green": "Malachite green"}
# For display, each molecule is drawn as a moderately coloured solution: twice the concentration used in the
# analysis, so its strongest band between 300 and 700 nm has absorbance 2 (1 % transmission).
HERO_A = 2.0
hi = [idx[k] for k, n in hero]
Th = 10 ** (-HERO_A * ABS[hi])
qf_h, qh_h = catches(EYES["fly"]["S"], Th), catches(EYES["human"]["S"], Th)
rgb_h, rgb_f = srgb(Th), fly_false_colour(qf_h)
dsf_h, dsh_h = rnl(np.log(np.clip(qf_h, 1e-6, None)), OMEGA), rnl(np.log(np.clip(qh_h, 1e-6, None)), OMEGA)
ncol = 7
nrow = int(np.ceil(len(hero) / ncol))
fig, axes = plt.subplots(nrow, ncol, figsize=(ncol * 1.9, nrow * 2.35 + 0.9))
for ax in axes.flat:
    ax.axis("off")
for j, (ax, (k, n)) in enumerate(zip(axes.flat, hero)):
    ax.add_patch(Wedge((0.5, 0.58), 0.38, 90, 270, facecolor=rgb_h[j], edgecolor="#c2c2c2", lw=0.8))
    ax.add_patch(Wedge((0.5, 0.58), 0.38, 270, 90, facecolor=rgb_f[j], edgecolor="#c2c2c2", lw=0.8))
    ax.plot([0.5, 0.5], [0.20, 0.96], color="white", lw=1.5)
    ax.text(0.30, 1.01, "you", ha="center", va="bottom", fontsize=7.5, color=INK2)
    ax.text(0.70, 1.01, "fly", ha="center", va="bottom", fontsize=7.5, color=INK2)
    ax.set_xlim(0, 1)
    ax.set_ylim(-0.25, 1.1)
    ax.set_aspect("equal")
    ax.text(0.5, 0.10, pretty.get(n, n), ha="center", va="top", fontsize=9, color=INK)
    ax.text(0.5, -0.12, f"ΔS fly {dsf_h[j]:.0f} · human {dsh_h[j]:.0f}",
            ha="center", va="top", fontsize=7.5, color=INK2)
fig.suptitle("Same molecules, two worlds: left half = what you see, right half = what a fruit fly sees",
             x=0.02, ha="left", fontsize=13, color=INK, y=0.995)
fig.text(0.02, 0.958, "Measured absorption spectra in sunlight, drawn as moderately coloured solutions. "
         "ΔS = colour difference from white, in just-noticeable differences.\n"
         "Fly side in false colour: UV (Rh3/Rh4) → blue, blue (Rh5) → green, green (Rh6) → red.",
         fontsize=8.5, color=INK2, ha="left", va="top", linespacing=1.5)
plt.tight_layout(rect=(0, 0, 1, 0.93))
fig.savefig(f"{FIG}/01_hero_human_vs_fly.png", dpi=200, facecolor="white")
plt.show()

# ---------- (2) chemistry: conjugation length vs lowest-energy band, coloured by who can see it ----------
cls_col = {"fly only": C_FLY, "human only": C_HUM, "both": C_BOTH, "neither": C_NONE}
d = cmp.dropna(subset=["conj_atoms", "lam_long"])
fig, ax = plt.subplots(figsize=(9, 5.2))
ax.axvspan(280, 390, color="#f1effa", zorder=0)
ax.text(285, d.conj_atoms.max() * 1.02, "UV: invisible to humans,\nseen by flies and bees", fontsize=8.5,
        color=INK2, va="top")
ax.text(395, d.conj_atoms.max() * 1.02, "visible to humans", fontsize=8.5, color=INK2, va="top")
for c in ["neither", "both", "human only", "fly only"]:
    s = d[d.visible_to == c]
    ax.scatter(s.lam_long, s.conj_atoms, s=26, color=cls_col[c], edgecolor="white", lw=0.6,
               label=f"{c} ({len(s)})", zorder=3)
for n, lab, off in [("Quercetin", "quercetin", (6, 6)), ("Lycopene", "lycopene", (6, 4)),
                    ("all_trans-Retinal", "retinal", (6, -12)), ("Methylene_blue", "methylene blue", (-30, 8)),
                    ("Curcumin", "curcumin", (6, -10)), ("Anthracene", "anthracene", (6, 8)),
                    ("Riboflavin", "riboflavin", (6, 4))]:
    m = d[d.name == n]
    if len(m):
        ax.annotate(lab, (m.lam_long.iloc[0], m.conj_atoms.iloc[0]), xytext=off, textcoords="offset points",
                    fontsize=8.5, color=INK)
ax.set_xlim(280, 700)
ax.set_xlabel("lowest-energy absorption band (nm)")
ax.set_ylabel("atoms in the largest conjugated π system")
ax.set_title(f"Longer conjugation pushes absorption to the red (Spearman ρ = "
             f"{spearmanr(d.conj_atoms, d.lam_long).correlation:.2f}, n = {len(d)})", loc="left", fontsize=11, color=INK)
ax.legend(title="colour visible to (≥ 1 JND)", frameon=False, fontsize=8.5, title_fontsize=8.5, loc="upper right")
clean_axes(ax)
plt.tight_layout()
fig.savefig(f"{FIG}/02_chemistry_map.png", dpi=200, facecolor="white")
plt.show()

# ---------- (3) biology: (a) the eye as a spectrometer, (b, c) opsin tuning vs random eyes ----------
fig, (a1, a2, a3) = plt.subplots(1, 3, figsize=(14, 4.2), gridspec_kw={"width_ratios": [1.3, 1, 1]})
eyes_b = ["fly", "fly (Rh6 600 nm)", "bee", "human"]
x = np.arange(len(eyes_b))
w = 0.36
for j, (col, lab, c) in enumerate([("MAE_UV_300_400", "UV band (300–400 nm)", C_FLY),
                                   ("MAE_vis_400_650", "visible band (400–650 nm)", C_HUM)]):
    v = dec.loc[eyes_b, col].values
    a1.bar(x + (j - 0.5) * w, v, w * 0.92, color=c, label=lab)
    for xi, vi in zip(x, v):
        a1.text(xi + (j - 0.5) * w, vi + 0.5, f"{vi:.0f}", ha="center", fontsize=8, color=INK)
a1.set_xticks(x)
a1.set_xticklabels(["fly", "fly\n(Rh6 at 600 nm)", "bee", "human"])
a1.set_ylabel("error recovering the band position (nm)")
a1.set_ylim(0, dec.loc[eyes_b, ["MAE_UV_300_400", "MAE_vis_400_650"]].values.max() * 1.3)   # room for the legend
a1.legend(frameon=False, fontsize=8.5, ncol=2, loc="upper center")
a1.set_title("a) The eye as a spectrometer (lower = better)", loc="left", fontsize=11, color=INK)
clean_axes(a1)


def ordinal(v):
    n = int(round(v))
    return f"{n}{'th' if 10 <= n % 100 <= 20 else {1: 'st', 2: 'nd', 3: 'rd'}.get(n % 10, 'th')}"


for ax, null, real, pct, ttl, note in [
        (a2, null5, s_fly, pct5, "b) Fly opsins vs 1,000 random 5-opsin eyes", f"Rh6 at 600 nm: {ordinal(pct600)}"),
        (a3, null3, s_bee, pct3, "c) Bee opsins vs 1,000 random 3-opsin eyes", None)]:
    ax.hist(null, bins=30, color=C_NONE, edgecolor="white")
    ax.axvline(real, color=C_FLY, lw=2)
    ax.annotate(f"real eye: {ordinal(pct)} percentile" + (f"\n({note})" if note else ""),
                xy=(real, ax.get_ylim()[1] * 0.97), xytext=(-8, 0), textcoords="offset points", ha="right", va="top",
                fontsize=8.5, color=INK, bbox=dict(boxstyle="round,pad=0.3", fc="white", ec="none", alpha=0.9))
    ax.set_xlabel("median colour difference between plant pigments (JND)")
    ax.set_title(ttl, loc="left", fontsize=11, color=INK)
    clean_axes(ax)
plt.tight_layout()
fig.savefig(f"{FIG}/03_biology.png", dpi=200, facecolor="white")
plt.show()
cmp.drop(columns=["cold", "span"]).to_csv(f"{ROOT}/results_compounds.csv")

# %%
# 6) Animation: an absorption band sweeping from UV to red, seen by a fly and by a human
import shutil
import matplotlib.animation as animation
from matplotlib.patches import Circle
from IPython.display import Image, display

centres = np.arange(290, 691, 5)
SIG = 45 / 2.3548                                       # band FWHM 45 nm
BAND_A = 1.0                                            # peak absorbance 1: the same scale as the analysis
fly_S, hum_S = EYES["fly"]["S"], EYES["human"]["S"]

fig = plt.figure(figsize=(10, 5.6), dpi=80)
gs = fig.add_gridspec(2, 2, width_ratios=[2.1, 1], height_ratios=[1.2, 1], hspace=0.5, wspace=0.12)
axS, axB, axC = fig.add_subplot(gs[0, 0]), fig.add_subplot(gs[1, 0]), fig.add_subplot(gs[:, 1])
for s, n in zip(fly_S, EYES["fly"]["names"]):
    axS.plot(WL, s, color=C_FLY, lw=1.3)
    peak = WL[np.argmax(np.where(WL > 420, s, 0))] if n == "Rh1" else WL[np.argmax(s)]   # Rh1: label its 478 nm band
    axS.text(peak, 1.04, n, color=C_FLY, fontsize=8, ha="center")
for s, n in zip(hum_S, ["S", "M", "L"]):
    axS.plot(WL, s, color=C_HUM, lw=1.3, ls="--")
    axS.text(WL[np.argmax(s)], 1.13, n, color=C_HUM, fontsize=8, ha="center")
axS.set_xlim(300, 700)
axS.set_ylim(0, 1.25)
axS.set_xlabel("wavelength (nm)")
axS.set_yticks([])
clean_axes(axS, grid_y=False)
band_artist = [None]
labels = EYES["fly"]["names"] + ["S", "M", "L"]
xb = np.r_[np.arange(5), np.arange(3) + 6]
bars = axB.bar(xb, np.zeros(8), 0.75, color=[C_FLY] * 5 + [C_HUM] * 3)
axB.set_xticks(xb)
axB.set_xticklabels(labels)
axB.set_ylim(0, 100)
axB.set_ylabel("light blocked (%)")
axB.text(2, 92, "fly receptors", ha="center", color=C_FLY, fontsize=9)
axB.text(7, 92, "human cones", ha="center", color=C_HUM, fontsize=9)
clean_axes(axB)
axC.set_xlim(0, 1)
axC.set_ylim(0, 1.05)
axC.set_aspect("equal")
axC.axis("off")
disc_h = axC.add_patch(Circle((0.5, 0.75), 0.2, edgecolor="#c2c2c2", lw=1))
disc_f = axC.add_patch(Circle((0.5, 0.25), 0.2, edgecolor="#c2c2c2", lw=1))
t_h = axC.text(0.5, 0.49, "", ha="center", fontsize=9.5, color=INK)
t_f = axC.text(0.5, -0.01, "", ha="center", fontsize=9.5, color=INK)
title = fig.suptitle("", x=0.03, ha="left", fontsize=13, color=INK)
fig.text(0.03, 0.905, "Blue lines: fruit-fly opsins (two in the UV). Dashed orange: human cones (blind below ~400 nm). "
         "Bottom disc: the same filter in fly false colour.", fontsize=8.5, color=INK2)


def frame(c):
    A = BAND_A * np.exp(-0.5 * ((WL - c) / SIG) ** 2)
    Tc = 10 ** (-A)[None, :]
    if band_artist[0] is not None:
        band_artist[0].remove()
    band_artist[0] = axS.fill_between(WL, 0, A / BAND_A, color="#6a4ce2", alpha=0.18, lw=0)
    qf, qh = catches(fly_S, Tc)[0], catches(hum_S, Tc)[0]
    for b, v in zip(bars, np.r_[(1 - qf) * 100, (1 - qh) * 100]):
        b.set_height(v)
    disc_h.set_facecolor(srgb(Tc)[0])
    disc_f.set_facecolor(fly_false_colour(qf[None, :])[0])
    t_h.set_text(f"you see  ·  ΔS {rnl(np.log(qh), OMEGA):.0f} JND")
    t_f.set_text(f"a fly sees  ·  ΔS {rnl(np.log(qf), OMEGA):.0f} JND")
    title.set_text(f"An absorption band at {c} nm (peak absorbance 1)")
    return []


frames = list(centres) + [centres[-1]] * 8               # forward sweep, short pause, then the GIF loops
anim = animation.FuncAnimation(fig, frame, frames=frames, blit=False)
anim.save(f"{FIG}/04_absorption_sweep.gif", writer=animation.PillowWriter(fps=12))
try:
    import imageio_ffmpeg
    ffmpeg = imageio_ffmpeg.get_ffmpeg_exe()
except ImportError:
    ffmpeg = shutil.which("ffmpeg")
if ffmpeg:
    plt.rcParams["animation.ffmpeg_path"] = ffmpeg
    anim.save(f"{FIG}/04_absorption_sweep.mp4", writer=animation.FFMpegWriter(fps=12, bitrate=1800))
else:
    print("MP4 skipped: no ffmpeg found")
frame(350)
fig.savefig(f"{FIG}/_preview_frame.png", dpi=45)            # tiny still for a quick look
plt.close(fig)
display(Image(filename=f"{FIG}/_preview_frame.png"))
for f in sorted(glob.glob(f"{FIG}/0*")):
    print(f"{os.path.basename(f):30s} {os.path.getsize(f) / 1e3:8.0f} kB")

# %% [markdown]
# ## Findings
#
# **Data:** 735 compounds with measured absorption spectra: 397 plant pigments (177 flavonoids, 44 carotenoids,
# 24 betaxanthins, 152 chlorophylls) and 338 dyes/common compounds; 405 matched to a PubChem structure. 590 compounds
# are scaled so their strongest band between 300 and 700 nm has absorbance 1; the other 145 have no band there (they
# absorb only in the deep UV) and keep their strongest band at absorbance 1.
#
# 1. **Chemistry decides the colour, biology decides who sees it.** The size of the conjugated π system tracks the
#    lowest-energy absorption band (Spearman ρ = 0.58, n = 325, p ≈ 10⁻³⁰). Compounds whose colour only a fly can see
#    absorb at a median of **335 nm** (IQR 312 to 356 nm), just below the ~390 nm edge of human vision.
# 2. **Flavonoids are an insect-only colour.** 161 of 177 flavonoids (91 %) are coloured to a fly (≥ 1 JND from white)
#    but invisible to us (median ΔS: fly 10.6, bee 10.0, human 0.0). Carotenoids and betaxanthins are coloured for
#    everyone; 6 blue dyes (e.g. methylene blue) are the reverse: coloured for us, nearly invisible to a fly.
# 3. **Fly metamers are rare, human metamers are everywhere.** Of 201,295 pairs of visible compounds, **28,309** look
#    identical to humans but clearly different to a fly (2,574 even when both are coloured for us); only **19** pairs
#    show the opposite.
# 4. **The fly eye is a UV spectrometer.** Recovering a molecule's band position from receptor signals (k-NN, 5-fold CV),
#    the fly beats humans in the UV (mean error 17.2 vs 21.0 nm; the bee does best, 14.5 nm) but not in the visible
#    (32.5 vs 27.7 nm). With Rh6 at its *in vivo* peak (~600 nm) the fly becomes the best overall (11.2 / 24.5 nm).
# 5. **No strong sign of opsin tuning to plant pigments.** For discriminating the 397 plant pigments, the honeybee
#    opsin set ranks at the **80th percentile** of 1,000 random 3-opsin eyes and the fruit fly set at the **62nd** of
#    random 5-opsin eyes. The bee ranks higher, as a pollinator might, but one random eye in five still beats it.
#
# **Limitations:** pigments are modelled in solution (transmission; strongest band between 300 and 700 nm at
# absorbance 1), not as surfaces such as petals;
# equal receptor noise (ω = 0.05) for every eye; Govardovskii A1 templates (fly opsins use 3-hydroxyretinal) and an
# approximate Rh1 UV sensitiser; the colour model is receptor-noise-limited, not yet the connectome colour circuit;
# band detection and PubChem name matching are heuristic.
#
# **Next steps:** flower reflectance spectra (FReD); the FlyWire-based hue circuit instead of RNL; a behavioural test
# (UV vs green T-maze choice) of the model's predictions.
