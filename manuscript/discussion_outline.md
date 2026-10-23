# Discussion outline (draft for the co-author meeting, 27 Oct 2026)

Working framing: this paper is the bacterial level of the experiment in
Livingston et al. (2017). That study found that, among protists, the
distribution of the predator *Didinium* predicted prey community composition
better than patch resource type did; that the predator acted through
preferential consumption of one prey and by magnifying the resource effect
on the less preferred prey; and that it enhanced the spatial signal in the
prey community through its limited dispersal (Livingston et al. 2017,
abstract). The Discussion asks whether each of these findings carries down
one trophic level, to the bacteria that the ciliates graze.

Notes in square brackets are for the authors and are not text. Values are
from the current analyses (ASV data; occurrence model with phylogeny
and sequencing depth, posterior mode 1 where relevant). All
references below were checked against Crossref; the claim each one supports
was checked against its abstract or a full-text passage (Scholar Gateway,
Consensus, Undermind), except where marked "title only".

## 1. Opening paragraph: the predator effect fades one level down

- Main result: at the protist level the predator was the strongest
  structuring factor; at the bacterial level its net effect on bacterial
  occurrence was null (total effect averaged over 339 ASVs 0.003, 95%
  interval −0.050 to 0.055), and *Didinium* did not change community
  composition once prey were excluded (db-RDA, Hellinger p ≈ 0.44).
- Resource supply and prey identity structured the bacteria instead: seed
  affected 61–62 of 339 ASVs, *Paramecium* was associated with fewer
  occurrences of 29–36 ASVs, and *Colpidium* had mixed associations (34–44
  positive, 22–25 negative). Without sequencing depth in the model,
  *Colpidium* looked clearly positive, because patches with more *Colpidium*
  tended to have more reads [a point for the Methods/Discussion, not a
  finding].
- Context: cascade strength varies widely among systems (Shurin et al.
  2002). In plankton mesocosms, a four-link cascade from copepods reached
  bacteria but was dampened for bacterial numbers while still changing
  bacterial diversity and activity (Zöllner et al. 2009), the same contrast
  we see between a null community-level effect and responses of particular
  taxa.

## 2. The cascade exists, but only for some taxa

- Path *a* reproduces the JAE mechanism: *Didinium* suppressed *Paramecium*
  (−1.00 SD of log abundance, 95% interval −1.28 to −0.70) but not
  *Colpidium* (+0.19, −0.06 to 0.47), i.e. preferential consumption of one
  prey.
- Path *b*: *Paramecium* was associated with fewer occurrences of many
  ASVs, so suppressing it favoured 32 ASVs indirectly (about 17 expected by
  chance); indirect effects made up most of the (null) total.
- Why the community-level effect cancels out (interpretation, three
  non-exclusive mechanisms):
  1. *Selective grazing.* Protist grazing shifts bacterial composition
     through cell size, morphology, motility, surface properties and
     toxicity, so different taxa gain or lose (Jürgens & Matz 2002; Matz &
     Kjelleberg 2005; Pernthaler 2005). Releasing one grazer helps only the
     taxa it was eating.
  2. *Compensation by other bacterivores.* Suppressing a ciliate predator in
     soil microcosms left bacterial abundance, richness and composition
     unchanged because bacterivorous flagellates increased (Maillard et al.
     2025). Here, *Colpidium* was not suppressed by *Didinium* and kept
     grazing; flagellates and amoebae were not counted [authors: were they
     present?].
  3. *Sampling the biofilm.* Our samples were biofilm scraped from the
     dishes. Grazing resistance depends on the match between bacterial
     phenotype and grazer feeding mode: the suspension-feeding *Paramecium*
     consumed planktonic *Pseudomonas* but not biofilm cells, whereas a
     surface-feeding amoeba did the reverse (Seiler et al. 2017). A
     suspension-feeding prey ciliate, and hence its predator, may reach
     the biofilm community only weakly. [Strong point for reviewers; keep.]
- Prey identity mattered more than the predator, consistent with microbial
  assemblages in pitcher-plant leaves, where predator identity, more than
  predator richness, structured the bacteria (Canter et al. 2018).
- LCBD result (new, analysis/39): patches with *Didinium* were
  compositionally more typical (relative LCBD −0.19 on the log scale, 95%
  interval −0.34 to −0.04); not supported in the disturbed-only model. In
  protist metacommunities, a specialist predator with dispersal generated
  source–sink dynamics and marginally lower beta diversity of its prey,
  whereas a generalist increased it (Johnston et al. 2016). *Didinium* is a
  specialist on *Paramecium*; a weak homogenising effect one level further
  down is consistent with this [interpretation; decide whether the LCBD
  result goes into the Results].

## 3. Responses are phylogenetically conserved for resource and prey, not for the predator

- Phylogenetic signal in the occurrence model: ρ = 0.73 (95% interval
  0.65–0.79). Which responses carry it (Pagel's λ, model without
  phylogeny): seed 0.71, *Colpidium* 0.48, *Paramecium* 0.45 (all
  P < 0.001); *Didinium* 0.19 (P = 0.045, not supported on the taxonomy
  tree); edge 0.03.
- Microbial traits are often phylogenetically conserved, at depths that
  differ among traits (Martiny et al. 2013, 2015), and responses of soil
  bacteria to an experimental perturbation (nitrogen addition) were
  conserved across continents (Isobe et al. 2019). Our result extends this
  to responses to a resource and to grazers in a single experiment. The
  traits that set vulnerability to grazing (size, morphology, motility,
  surface properties; Jürgens & Matz 2002) are plausible candidates for the
  conserved response to prey.
- The predator, acting only through its prey, does not select lineages,
  which fits section 2: its effect is small and spread across unrelated
  taxa.
- Links to the JAE "magnified resource effect on the less preferred prey":
  [authors to decide whether to test whether the bacterial resource
  response depends on prey identity; not tested here.]
- Caveat: λ estimated on the 339 most prevalent ASVs, not a random sample
  (Pearse et al. 2025).

## 4. Space and disturbance at two trophic levels

- Bacteria were spatially structured in the undisturbed landscapes but not
  in the disturbed ones (db-RDA global spatial tests), and disturbance
  increased total beta diversity (BDtotal 0.12 and 0.22 undisturbed; 0.30
  and 0.29 disturbed). Two landscapes per regime: descriptive.
- The spatial structure is local: a smooth latent spatial term improved the
  prediction of patches left out at random (Δelpd +142, SE 52), but not of
  an unsampled part of a landscape, and MEMs worsened prediction.
- Disturbance and beta diversity, two expectations:
  - Disturbance as a filter makes assembly more deterministic and lowers
    beta diversity (pond drought; Chase 2007).
  - In bacteria, disturbance has instead increased the role of stochastic
    assembly (soil bacteria after wildfire; Ferrenberg et al. 2013).
  - Our bacterial pattern (higher beta diversity, weaker spatial
    structure after disturbance) matches the second.
- In protist microcosm metacommunities, dispersal lowered beta diversity
  only in the absence of disturbance (Ojima & Jiang 2017), and immigration
  from undisturbed patches drove recovery of disturbed ones (Altermatt et
  al. 2011). In our disturbed landscapes, repeated resetting of patches
  likely outpaced the homogenising effect of dispersal [interpretation].
- Comparison with protists (resource vs. MEMs, adjusted R²;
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
  through limited dispersal. For bacteria we found no evidence of
  predator-driven spatial structure [not directly tested; keep "no
  evidence" only if the authors agree].

## 5. An unexpected dominant: the *Legionella*-like lineage

- One ASV, about half of all reads, dominated almost every patch; it is
  identical to *Legionella*-like bacteria of the testate amoeba *Arcella*
  (Gomaa et al. 2018) and distant from described species; it was also the
  largest contributor to beta diversity (SCBD) in three of four landscapes.
- *Legionella* multiplies inside free-living amoebae (Rowbotham 1980, title
  only), undescribed *Legionella* species have been isolated from naturally
  infected amoebae (Newsome et al. 1998), and Legionellales infect many
  unrelated amoeboid protists, with the amoeboid morphotype rather than
  phylogeny determining host suitability (Solbach et al. 2021).
- Implication: free-living or testate amoebae were probably present in the
  microcosms, outside the designed food web, and part of the bacterial
  community may be shaped by protist hosts rather than protist grazers
  [interpretation; the authors should say whether amoebae were seen].

## 6. Limitations (short)

- Two landscapes per disturbance regime; intermediate disturbance not
  sequenced; one sampling time.
- The split of residual variation into space and co-occurrence was not
  identified (three posterior modes); only fixed effects, the fixed
  fraction, cross-validation and db-RDA are reported as robust.
- DNA-based occurrence includes dead cells: relic DNA can inflate diversity
  in soil (Carini et al. 2016), although across several ecosystems it had
  minimal effect on diversity estimates on average (Lennon et al. 2018).
- The biofilm was sampled, not the water column (see section 2).

## 7. Closing paragraph

- One-paragraph synthesis for the two papers together: in these landscapes,
  the predator organised the protists (Livingston et al. 2017), while the
  bacteria tracked resources and the identity of their grazers, with the
  predator visible only through its preferred prey and a weak homogenising
  effect. Predators may be key to metacommunity structure at the level
  they consume, but their influence attenuates further down
  [interpretation].

## References (all checked against Crossref)

Altermatt F, Bieger A, Carrara F, Rinaldo A, Holyoak M (2011) Effects of
connectivity and recurrent local disturbances on community structure and
population density in experimental metacommunities. *PLoS ONE* 6: e19525.
doi:10.1371/journal.pone.0019525

Canter EJ, Cuellar-Gempeler C, Pastore AI, Miller TE, Mason OU (2018)
Predator identity more than predator richness structures aquatic microbial
assemblages in *Sarracenia purpurea* leaves. *Ecology* 99: 652–660.
doi:10.1002/ecy.2128

Carini P, Marsden PJ, Leff JW, Morgan EE, Strickland MS, Fierer N (2016)
Relic DNA is abundant in soil and obscures estimates of soil microbial
diversity. *Nature Microbiology* 2: 16242. doi:10.1038/nmicrobiol.2016.242

Chase JM (2007) Drought mediates the importance of stochastic community
assembly. *Proceedings of the National Academy of Sciences* 104:
17430–17434. doi:10.1073/pnas.0704350104

Ferrenberg S, O'Neill SP, Knelman JE, Todd B, Duggan S, Bradley D, Robinson
T, Schmidt SK, Townsend AR, Williams MW, Cleveland CC, Melbourne BA, Jiang
L, Nemergut DR (2013) Changes in assembly processes in soil bacterial
communities following a wildfire disturbance. *The ISME Journal* 7:
1102–1111. doi:10.1038/ismej.2013.11

Gomaa F, Gersh M, Cavanaugh CM (2018) Diverse *Legionella*-like bacteria
associated with testate amoebae of the genus *Arcella* (Arcellinida:
Amoebozoa). *Journal of Eukaryotic Microbiology* 65: 661–668.

Isobe K, Allison SD, Khalili B, Martiny AC, Martiny JBH (2019) Phylogenetic
conservation of bacterial responses to soil nitrogen addition across
continents. *Nature Communications* 10: 2499.
doi:10.1038/s41467-019-10390-y

Johnston NK, Pu Z, Jiang L (2016) Predator identity influences metacommunity
assembly. *Journal of Animal Ecology* 85: 1161–1170.
doi:10.1111/1365-2656.12551

Jürgens K, Matz C (2002) Predation as a shaping force for the phenotypic and
genotypic composition of planktonic bacteria. *Antonie van Leeuwenhoek* 81:
413–434. doi:10.1023/A:1020505204959

Lennon JT, Muscarella ME, Placella SA, Lehmkuhl BK (2018) How, when, and
where relic DNA affects microbial diversity. *mBio* 9: e00637-18.
doi:10.1128/mBio.00637-18

Livingston G, Fukumori K, Provete DB, Kawachi M, Takamura N, Leibold MA
(2017) Predators regulate prey species sorting and spatial distribution in
microbial landscapes. *Journal of Animal Ecology* 86: 501–510.
doi:10.1111/1365-2656.12639

Maillard F, Klinghammer F, Beatty BH, Zou H, Lara E, Hammer EC, Tunlid A,
Kennedy PG (2025) Keystone protist suppression triggers mesopredator release
and biotic homogenization in complex soil microbial communities. *The ISME
Journal* 19: wraf253. doi:10.1093/ismejo/wraf253

Martiny AC, Treseder K, Pusch G (2013) Phylogenetic conservatism of
functional traits in microorganisms. *The ISME Journal* 7: 830–838.
doi:10.1038/ismej.2012.160

Martiny JBH, Jones SE, Lennon JT, Martiny AC (2015) Microbiomes in light of
traits: a phylogenetic perspective. *Science* 350: aac9323.
doi:10.1126/science.aac9323

Matz C, Kjelleberg S (2005) Off the hook – how bacteria survive protozoan
grazing. *Trends in Microbiology* 13: 302–307.
doi:10.1016/j.tim.2005.05.009

Newsome AL, Scott TM, Benson RF, Fields BS (1998) Isolation of an amoeba
naturally harboring a distinctive *Legionella* species. *Applied and
Environmental Microbiology* 64: 1688–1693.
doi:10.1128/AEM.64.5.1688-1693.1998

Ojima MN, Jiang L (2017) Interactive effects of disturbance and dispersal on
community assembly. *Oikos* 126: 682–691. doi:10.1111/oik.03265

Pearse WD, Davies TJ, Wolkovich EM (2025) How to define, use, and interpret
Pagel's λ (lambda) in ecology and evolution. *Global Ecology and
Biogeography* 34: e70012. doi:10.1111/geb.70012

Pernthaler J (2005) Predation on prokaryotes in the water column and its
ecological implications. *Nature Reviews Microbiology* 3: 537–546.
doi:10.1038/nrmicro1180

Rowbotham TJ (1980) Preliminary report on the pathogenicity of *Legionella
pneumophila* for freshwater and soil amoebae. *Journal of Clinical
Pathology* 33: 1179–1183. doi:10.1136/jcp.33.12.1179

Seiler C, van Velzen E, Neu TR, Gaedke U, Berendonk TU, Weitere M (2017)
Grazing resistance of bacterial biofilms: a matter of predators' feeding
trait. *FEMS Microbiology Ecology* 93: fix112. doi:10.1093/femsec/fix112

Shurin JB, Borer ET, Seabloom EW, Anderson K, Blanchette CA, Broitman B,
Cooper SD, Halpern BS (2002) A cross-ecosystem comparison of the strength
of trophic cascades. *Ecology Letters* 5: 785–791.
doi:10.1046/j.1461-0248.2002.00381.x

Solbach MD, Bonkowski M, Dumack K (2021) Novel endosymbionts in rhizarian
amoebae imply universal infection of unrelated free-living amoebae by
Legionellales. *Frontiers in Cellular and Infection Microbiology* 11:
642216. doi:10.3389/fcimb.2021.642216

Zöllner E, Hoppe HG, Sommer U, Jürgens K (2009) Effect of
zooplankton-mediated trophic cascades on marine microbial food web
components (bacteria, nanoflagellates, ciliates). *Limnology and
Oceanography* 54: 262–275. doi:10.4319/lo.2009.54.1.0262
