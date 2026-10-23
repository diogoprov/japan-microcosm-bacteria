# Discussion outline (draft for the co-author meeting, 27 Oct 2026)

Working framing: this paper is the bacterial level of the experiment in
Livingston et al. (2017). That study found that, among protists, the
distribution of the predator *Didinium* predicted prey community composition
better than patch resource type did; that the predator acted through
preferential consumption of one prey and by magnifying the resource effect
on the less preferred prey; and that it enhanced the spatial signal in the
prey community through its limited dispersal (Livingston et al. 2017,
abstract). The Discussion asks whether each of these three findings carries
down one trophic level, to the bacteria that the ciliates graze.

Notes in square brackets are for the authors and are not text. Values are
from the current analyses (ASV data, posterior mode 1 where relevant).
References not yet verified are marked [CITAR: ...].

## 1. Opening paragraph: the predator effect fades one level down

- Main result: at the protist level the predator was the strongest
  structuring factor; at the bacterial level its net effect on bacterial
  occurrence was null (total effect averaged over 339 ASVs 0.041, 95%
  interval −0.032 to 0.118), and *Didinium* did not change community
  composition once prey were excluded (db-RDA, Hellinger p ≈ 0.44).
- Resource supply and prey identity structured the bacteria instead: seed
  affected 44–51 of 339 ASVs, *Paramecium* and *Colpidium* had opposite
  associations.
- One sentence placing this in the attenuation of trophic cascades with
  each link [CITAR: cascade attenuation / strength across trophic levels].

## 2. The cascade exists, but only for some taxa

- Path *a* reproduces the JAE mechanism: *Didinium* suppressed *Paramecium*
  (−1.00 SD of log abundance, 95% interval −1.28 to −0.70) but not
  *Colpidium* (+0.19, −0.06 to 0.47), i.e. preferential consumption of one
  prey.
- Path *b*: *Paramecium* was associated with fewer occurrences of many
  ASVs, so suppressing it favoured 28 ASVs indirectly (about 17 expected by
  chance); indirect effects made up about two thirds of the total.
- Why the community-level effect cancels out: positive indirect effects on
  some taxa, near-zero direct effects, and responses of opposite sign
  across the community. [Interpretation; check against grazing-selectivity
  literature: CITAR: size-selective / prey-selective grazing of bacteria by
  ciliates.]
- LCBD result (new, analysis/39): patches with *Didinium* were
  compositionally more typical (relative LCBD −0.19 on the log scale, 95%
  interval −0.35 to −0.04), consistent with a weak homogenising effect of the
  predator; not supported in the disturbed-only model. [Decide whether this
  goes into the Results; it is modest.]

## 3. Responses are phylogenetically conserved for resource and prey, not for the predator

- Pagel's λ: seed 0.71, *Colpidium* 0.48, *Paramecium* 0.45 (all
  P < 0.001); *Didinium* 0.19 (P = 0.045, not supported on the taxonomy
  tree); edge 0.03.
- Interpretation: responses to resource and grazing map onto lineages,
  as expected if they depend on conserved traits (e.g. growth rate,
  grazing resistance, morphology) [CITAR: phylogenetic conservatism of
  bacterial traits; CITAR: grazing-resistance traits in bacteria]. The
  predator, acting only indirectly, does not select lineages.
- Links to the JAE "magnified resource effect on the less preferred prey":
  [authors to decide whether the bacterial resource response depends on
  prey identity; not tested here.]
- Caveat: λ estimated on the 339 most prevalent ASVs, not a random sample
  (Pearse et al. 2025).

## 4. Space and disturbance at two trophic levels

- Bacteria were spatially structured in the undisturbed landscapes but not
  in the disturbed ones; disturbance also increased total beta diversity
  (BDtotal 0.13 and 0.22 undisturbed; 0.30 and 0.29 disturbed). Two
  landscapes per regime: descriptive.
- The spatial structure is local: a smooth latent spatial term improved the
  prediction of patches left out at random (Δelpd +142, SE 52), but not of
  an unsampled part of a landscape, and MEMs worsened prediction.
- Same partition for both communities (resource vs. MEMs, adjusted R²,
  output/phase1/extras_asv/bacteria_vs_protists_vp.csv):

  | Landscape | Bacteria: resource | Bacteria: space | Protists: resource | Protists: space |
  |---|---|---|---|---|
  | No_2 | 0.02 | 0.08 | 0.29 | 0.00 |
  | No_3 | 0.02 | 0.14 | 0.01 | 0.25 |
  | High_2 | 0.01 | −0.01 | 0.08 | 0.06 |
  | High_3 | 0.09 | 0.09 | 0.06 | 0.03 |

  [Caution before using this table: the protist partition here has resource
  and MEMs only, with *Didinium* inside the response, whereas JAE 2017 used
  the predator as a separate explanatory set; the numbers are not
  comparable with the JAE tables. In this simpler partition, neither level
  shows a clean disturbance contrast: for bacteria the spatial fraction is
  lowest in High_2 (−0.01), but High_3 (0.09) is similar to No_2 (0.08);
  for protists the lowest value is in undisturbed No_2, and the protist
  resource fraction is large only in No_2. The "spatial structure only in
  undisturbed landscapes" result rests on the db-RDA global spatial tests,
  not on this table.]
- Contrast with JAE: the predator enhanced the spatial signal of its prey
  through limited dispersal. For bacteria we found no predator-driven
  spatial structure [not directly tested; say "no evidence" only if the
  authors agree]. Bacterial spatial structure more likely reflects
  dispersal with the transferred medium [CITAR: dispersal of bacteria in
  microcosm metacommunities].

## 5. An unexpected dominant: the *Legionella*-like lineage

- One ASV, about half of all reads, dominated almost every patch; it is
  identical to *Legionella*-like bacteria of the testate amoeba *Arcella*
  (Gomaa et al. 2018) and distant from described species; it was also the
  largest contributor to beta diversity (SCBD) in three of four landscapes.
- Implication: an amoeba-associated lineage, so free-living amoebae were
  probably present in the microcosms, outside the designed food web
  [interpretation; the authors should say whether amoebae were seen].
  [CITAR: Legionella replication in free-living amoebae / protist hosts.]
- Why it matters for the follow-up: part of the bacterial community may be
  shaped by protist hosts rather than protist grazers.

## 6. Limitations (short)

- Two landscapes per disturbance regime; intermediate disturbance not
  sequenced; one sampling time.
- The split of residual variation into space and co-occurrence was not
  identified (three posterior modes); only fixed effects, the fixed
  fraction, cross-validation and db-RDA are reported as robust.
- DNA-based occurrence does not separate active from dormant or dead cells
  [CITAR].

## 7. Closing paragraph

- One-paragraph synthesis for the two papers together: in these landscapes,
  the predator organised the protists (JAE 2017), while the bacteria
  tracked resources and the identity of their grazers, with the predator
  visible only through its preferred prey. Predators may be key to
  metacommunity structure at the level they consume, but their influence
  attenuates further down [interpretation].

## References used in this outline (verified)

- Gomaa F, Gersh M, Cavanaugh CM (2018) *J Eukaryot Microbiol* 65: 661–668.
- Livingston G, Fukumori K, Provete DB, Kawachi M, Takamura N, Leibold MA
  (2017) *J Anim Ecol* 86: 501–510. doi:10.1111/1365-2656.12639
- Pearse WD, Davies TJ, Wolkovich EM (2025) *Glob Ecol Biogeogr* 34: e70012.
