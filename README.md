<h1 align="center">Fly-eye spectroscopy</h1>

<p align="center"><em>What does a molecule look like to a fruit fly?</em></p>

<p align="center">
  <a href="https://colab.research.google.com/github/sinxcosx11/fly-eye-spectroscopy/blob/main/fly_eye_spectroscopy.ipynb">
    <img src="https://colab.research.google.com/assets/colab-badge.svg" alt="Open in Colab">
  </a>
</p>

<p align="center">
  <img src="figures/01_hero_human_vs_fly.png" alt="Fourteen molecules drawn as split discs: the human view on the left, the fruit-fly view on the right" width="920">
</p>
<p align="center"><sub>Fourteen real molecules, each drawn as a moderately coloured solution. The left half is the colour you would see,<br>
the right half shows how the fly's receptors respond, in false colour (see <a href="#what-the-fly-side-really-shows">what the fly side really shows</a>).</sub></p>

---

This started with a simple question: if a fruit fly looked at the same molecules we do, would it see the same colours?
Flies have two photoreceptors tuned to ultraviolet and we have none, so the short answer is obviously "no". What I
wanted to know was *how* different their world looks, using real measurements rather than hand-waving.

So I took the measured absorption spectra of 735 molecules (plant pigments such as flavonoids, carotenoids and
chlorophylls, plus a few hundred common dyes) and ran them through simple models of three eyes: a fruit fly, a
honeybee and a human.

I made this out of curiosity, with a lot of help from [Claude Code](https://claude.com/claude-code), mostly as a way
to learn how colour vision, chemistry and a bit of data science fit together. It's an educational project, not a
research paper, so please read the numbers below with the caveats further down in mind.

## Watching a colour appear

<p align="center">
  <img src="figures/04_absorption_sweep.gif" alt="An absorption band sweeping from 290 to 690 nm, with fly receptor and human cone responses" width="780">
</p>
<p align="center"><sub>A single idealised absorption band, at peak absorbance 1 like the molecules in the analysis, slides from the UV into the red. <a href="figures/04_absorption_sweep.mp4">MP4 version</a></sub></p>

While the band sits in the UV, somewhere between 300 and 390 nm, you would see a perfectly clear, colourless filter. The fly's Rh3
and Rh4 receptors, on the other hand, lose a big share of their light, and to the fly the same filter looks
distinctly coloured. Once the band moves into the visible range we both see colour again, just not the same one.

## What I found

**Most flavonoids are an insect-only colour.** 161 of the 177 flavonoids in the dataset are visibly tinted to a fly
but completely colourless to us: a typical one sits about 10 just-noticeable steps away from white for the fly and
0 for us. Flavonoids are what paint the UV "nectar guides" on many flowers, patterns that insects see and we don't, so
it was nice to see that fall out of the data. Most of the remaining 16 (catechins, chromanes and the like) absorb so
deep in the UV that even the fly barely notices them.

**Chemistry decides where a molecule absorbs; biology decides who notices.** Molecules with longer conjugated
π systems absorb further towards the red (Spearman ρ = 0.58 across 325 structures), the textbook rule you learn in
organic chemistry. The molecules only a fly can see cluster around 335 nm, just below the edge of human vision.

<p align="center">
  <img src="figures/02_chemistry_map.png" alt="Conjugation size against absorption band, coloured by which eye can see the molecule" width="760">
</p>

**We get fooled far more often than flies do.** Out of about 201,000 pairs of molecules that look coloured to at
least one of the two eyes, 28,309 pairs look identical to a human but clearly different to a fly. Going the other way,
only 19 pairs fool the fly but not us.

**A fly's eye works a bit like a small UV spectrometer.** Given only its five receptor signals, you can estimate where
a molecule absorbs more accurately from the fly's eye than from our three cones in the UV (about 17 nm error versus
21 nm), though not in the visible range. The honeybee is even better in the UV (about 15 nm). If you use the newer
*in vivo* estimate for the fly's green receptor (Rh6 peaking near 600 nm instead of 508 nm), the fly comes out ahead
across the whole range.

**Bees look a little better suited to plant pigments than fruit flies, but only a little.** I compared each real eye
with 1,000 random eyes built from the same number of receptors. For telling plant pigments apart, the honeybee's
receptor set lands in the 80th percentile and the fruit fly's in the 62nd. That fits their lifestyles (bees are
pollinators, while fruit flies mostly care about rotting fruit and yeast), but one random eye in five still beats the
real bee, so I wouldn't call either eye tuned to plant pigments on this evidence alone.

<p align="center">
  <img src="figures/03_biology.png" alt="Left: error in recovering the absorption band for each eye. Middle and right: real opsin sets compared with random eyes" width="920">
</p>

## How it works

For each molecule, the notebook:

1. takes its **measured absorption spectrum** from the PhotochemCAD databases and scales it so that its strongest band
   between 300 and 700 nm, the range where sunlight and all three eyes overlap, has an absorbance of 1 (molecules
   with no band there keep their strongest band, deeper in the UV, at 1);
2. shines **real midday sunlight** through it (an NREL solar spectrum);
3. works out how much light each **photoreceptor** catches. For the fly that's Rh3, Rh4, Rh5, Rh1 and Rh6, for the
   bee its UV, blue and green receptors, and for us the S, M and L cones;
4. turns those receptor signals into a **colour difference** with the receptor-noise-limited model of Vorobyev &
   Osorio, measured in "just-noticeable differences";
5. pulls each molecule's **structure** from PubChem and measures its conjugated system with RDKit.

## What the fly side really shows

Nobody can show you what a fly actually experiences, and these pictures don't pretend to. The fly side is
**false colour**, the same trick used for UV photographs of flowers. Each of the fly's receptor signals is shown on a
channel we can see: UV (Rh3 and Rh4 together) as blue, blue (Rh5) as green and green (Rh6) as red. So a yellow
tint on the fly side doesn't mean "the fly sees yellow". It means the molecule takes away UV light while leaving
blue and green alone, something the fly can detect and you can't.

What you *can* read from it:

- If the fly side is white, the fly's receptors respond just as they would to plain light.
- If two fly sides look different, the fly could most likely tell those molecules apart.
- The ΔS numbers under each disc are the honest measure: how many just-noticeable steps the colour is away from
  white, for each eye.

What gets lost: the false colour squeezes five receptor types into three channels. The two UV receptors are averaged,
and Rh1 (the broad receptor used mostly for motion) is left out, so some differences the fly could pick up don't
show in the picture. The ΔS values do take all five receptors into account.

## Try it yourself

The easiest way is the **Open in Colab** button at the top. Run all the cells and the notebook downloads the data on
its own; it takes a few minutes, mostly for the PubChem look-ups.

To run it locally, install the packages in `requirements.txt` and open `fly_eye_spectroscopy.ipynb` in Jupyter.
`fly_eye_spectroscopy.py` is the same notebook as plain text, which is easier to read in diffs, and
`python make_notebook.py` rebuilds the `.ipynb` from it. Per-molecule results are in `results_compounds.csv`.

## Caveats

This is a simplified model, and it's worth being upfront about where it cuts corners:

- The pigments are treated as **solutions in a cuvette**, not as real surfaces like petals or fruit skin.
- **Concentration matters.** Every molecule is compared at the concentration where its strongest band between 300
  and 700 nm has absorbance 1, roughly a dilute solution, and the hero figure doubles that. This way flavonoids are
  judged by their own band near 350 nm rather than by their much stronger band around 210 nm, which neither sunlight
  nor eyes reach. The 145 molecules with no band in that range (mostly simple aromatics, plus flavonoids such as
  catechins) keep their strongest band at absorbance 1. At these concentrations flavonoids stay colourless to us,
  which matches real solutions; as solids some of them, quercetin for example, look pale yellow because the tail of
  their UV band creeps into the violet. Lycopene looks orange here, as it does in solution, rather than the deep red
  of a ripe tomato.
- **An earlier version** scaled every molecule by its strongest band anywhere in its spectrum. Switching to the rule
  above roughly doubled the flavonoids' colour differences for the fly and weakened the opsin comparison (the bee and
  fly percentiles were 90th and 75th before), while the other conclusions stayed the same.
- Every eye gets the **same receptor noise**, so the differences come purely from where the receptors are tuned.
- The receptor curves are **standard templates**. Fly opsins actually use a slightly different chromophore, and the
  peak of the fly's Rh6 is still debated, which is why both values appear above.
- The colour model works at the **receptor level**. It doesn't yet use the fly's actual colour circuitry from its
  brain wiring diagram.
- "Visible" here means "different from white". It says nothing about whether a fly would actually be **attracted**
  to it; that would need behavioural experiments.

## Data and credits

The notebook downloads all third-party data itself, so none of it is redistributed here.

- **Spectra:** PhotochemCAD databases by Taniguchi & Lindsey ([photochemcad.com](https://www.photochemcad.com)), including the NREL solar spectra
- **Human colour vision:** CIE 1931 colour-matching functions and Stockman & Sharpe (2000) cone fundamentals from [CVRL](http://www.cvrl.org)
- **Structures:** [PubChem](https://pubchem.ncbi.nlm.nih.gov)
- **Receptor templates:** Govardovskii et al. (2000), *Visual Neuroscience*
- **Colour model:** Vorobyev & Osorio (1998), *Proceedings of the Royal Society B*
- ***Drosophila* receptor sensitivities:** [PMC6784940](https://pmc.ncbi.nlm.nih.gov/articles/PMC6784940); *in vivo* Rh6 shift: [PMC7588446](https://pmc.ncbi.nlm.nih.gov/articles/PMC7588446)
- **Honeybee receptors and flower colours:** Peitsch et al. (1992) and Chittka & Menzel (1992), *Journal of Comparative Physiology A*
