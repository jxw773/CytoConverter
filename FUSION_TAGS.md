# CytoConverter fusion tag lookup

Every rebuilt chromosome (Derivative_table and Breakpoint_table, column Tags) carries one tag:
key=value pairs separated by `;`, for example

    event=t;product=derivative;role=partner;chromosomes=2;centromeres=1;arms=segment;balance=balanced;copy=neutral;shape=linear;material=identified;group=exchange

The pairs can be read in any order. In R: `tag_value(tags, "event")` returns one key's value,
`has_tag(tags, "centromeres", "2")` tests a value. Values are matched as whole tokens, so `dic` never
matches `idic`. On the command line, split on `;` and match `key=value` exactly.

## How a tag is built

1. Descriptor rules: the legacy descriptor (the `#...` part of Type, kept for the fusion graph colours) sets its pairs.
2. Computed from the rebuilt chromosome: `chromosomes` (distinct chromosomes in its segments), `material`
   (`unknown` when a segment is `?`), `neocentromere`, `shape` (`ring` for a ring).
3. Pattern rules: a Perl regular expression on the abnormality as written sets a pair when it matches.

Later steps replace earlier values of the same key. A descriptor with no rule gets `unmapped=yes`.

## Keys and values

### event

ISCN operation that made the chromosome

| Value | Meaning | Source |
|---|---|---|
| `t` | translocation | default |
| `del` | deletion | default |
| `add` | additional material of unknown origin | default |
| `inv` | inversion | default |
| `dup` | duplication | default |
| `trp` | triplication | default |
| `qdp` | quadruplication | default |
| `ins` | insertion | default |
| `i` | isochromosome | default |
| `ider` | isoderivative chromosome | default |
| `idic` | isodicentric chromosome | default |
| `dic` | dicentric chromosome | default |
| `trc` | tricentric chromosome | default |
| `dicr` | dicentric ring chromosome | default |
| `r` | ring chromosome | default |
| `hsr` | homogeneously staining region | default |
| `tas` | telomeric association | default |
| `fis` | centric fission | default |
| `der` | derivative chromosome (several changes) | default |
| `rob` | Robertsonian translocation | default |
| `rec` | recombinant chromosome | default |
| `fra` | fragile site | default |
| `neo` | neocentric chromosome (new centromere) | default |
| `trcr` | tricentric ring chromosome | default |

### product

kind of chromosome it produced

| Value | Meaning | Source |
|---|---|---|
| `derivative` | derivative chromosome | default |
| `isochromosome` | isochromosome | default |
| `dicentric` | dicentric chromosome | default |
| `tricentric` | tricentric chromosome | default |
| `ring` | ring chromosome | default |
| `fragment` | fragment | default |
| `rearranged` | chromosome rearranged in place | default |

### role

part the chromosome plays in a two-chromosome event

| Value | Meaning | Source |
|---|---|---|
| `partner` | exchange partner | default |
| `donor` | insertion donor | default |
| `recipient` | insertion recipient | default |

### chromosomes

number of different chromosomes joined in it

| Value | Meaning | Source |
|---|---|---|
| `1` | one chromosome | default |
| `2` | two chromosomes | default |
| `3+` | three or more chromosomes | default |

### centromeres

number of centromeres (0 for an acentric fragment)

| Value | Meaning | Source |
|---|---|---|
| `0` | no centromere | default |
| `1` | one centromere | default |
| `2` | two centromeres | default |
| `3` | three centromeres | default |

### arms

what a breakpoint joins: whole arms at the centromere, or arm segments

| Value | Meaning | Source |
|---|---|---|
| `whole` | whole arms (joined at the centromere) | default |
| `segment` | arm segments (joined inside an arm) | default |

### balance

whether the event as written leaves copy number unchanged

| Value | Meaning | Source |
|---|---|---|
| `balanced` | balanced | default |
| `unbalanced` | unbalanced | default |
| `unknown` | balance unknown | default |

### copy

copy-number effect of the chromosome

| Value | Meaning | Source |
|---|---|---|
| `neutral` | copy neutral | default |
| `loss` | loss | default |
| `gain` | gain | default |
| `amplification` | amplification | default |
| `mixed` | mixed gain and loss | default |
| `unknown` | copy change unknown | default |

### shape

linear or ring

| Value | Meaning | Source |
|---|---|---|
| `linear` | linear chromosome | default |
| `ring` | ring chromosome | default |

### material

whether all of the chromosome's material is identified

| Value | Meaning | Source |
|---|---|---|
| `identified` | all material identified | default |
| `unknown` | material of unknown origin | default |

### neocentromere

whether a new centromere was written (neo)

| Value | Meaning | Source |
|---|---|---|
| `yes` | neocentromere | default |

### group

supergroup of the descriptor

| Value | Meaning | Source |
|---|---|---|
| `exchange` | exchange between chromosomes | default |
| `intrachromosomal` | rearranged within one chromosome | default |
| `copy_change` | copy-number change within one chromosome | default |
| `centromere` | centromere and symmetry change | default |
| `unidentified` | partly unidentified | default |

### detail

one value per legacy fusion type: the default level of the fusion graph colours

| Value | Meaning | Source |
|---|---|---|
| `t_balanced` | balanced translocation | default |
| `der_t` | derivative chromosome from a translocation | default |
| `der_t_whole_arm` | derivative from a whole-arm translocation | default |
| `t` | translocation, balance not known | default |
| `rob` | Robertsonian translocation | default |
| `der_rob` | derivative from a Robertsonian translocation | default |
| `ins_donor` | insertion donor chromosome | default |
| `ins_recipient` | insertion recipient chromosome | default |
| `der_ins_recipient` | derivative insertion recipient chromosome | default |
| `rec` | recombinant chromosome | default |
| `inv` | inversion | default |
| `ins` | insertion within one chromosome | default |
| `fra` | fragile site | default |
| `del` | deletion | default |
| `dup` | duplication | default |
| `trp` | triplication | default |
| `qdp` | quadruplication | default |
| `hsr` | homogeneously staining region | default |
| `i` | isochromosome | default |
| `der_i` | isochromosome of a derivative | default |
| `ider` | isoderivative chromosome | default |
| `idic` | isodicentric chromosome | default |
| `dic` | dicentric chromosome | default |
| `trc` | tricentric chromosome | default |
| `tas` | telomeric association | default |
| `r` | ring chromosome | default |
| `dicr` | dicentric ring chromosome | default |
| `trcr` | tricentric ring chromosome | default |
| `fis` | centric fission | default |
| `neo` | neocentric chromosome | default |
| `add` | additional material of unknown origin | default |
| `der` | derivative chromosome (several changes) | default |

### unmapped

descriptor with no rule: add one

| Value | Meaning | Source |
|---|---|---|
| `yes` | no descriptor rule matched | default |

### part

part of a rebuilt chromosome, compared with the normal chromosome it is built on

| Value | Meaning | Source |
|---|---|---|
| `original` | original material of the main chromosome | default |
| `translocated_balanced` | translocated material from another chromosome, balanced translocation | default |
| `translocated_unbalanced` | translocated material from another chromosome, unbalanced translocation | default |
| `foreign` | other foreign material inserted from another chromosome (insertion, dicentric ...) | default |
| `unknown` | inserted material of unknown origin | default |
| `inverted` | inverted segment | default |
| `duplicated` | duplicated segment (2 copies on the chromosome) | default |
| `triplicated` | triplicated segment (3 copies) | default |
| `quadruplicated` | quadruplicated segment (4 copies) | default |
| `amplified` | amplified segment (5 or more copies) | default |
| `deleted` | deleted material (missing from the main chromosome) | default |
| `ring` | whole ring chromosome (qualitative change) | default |
| `dicentric` | whole dicentric chromosome (qualitative change) | default |
| `tricentric` | whole tricentric chromosome (qualitative change) | default |
| `isochromosome` | whole isochromosome (qualitative change) | default |
| `fragment` | whole acentric fragment (qualitative change) | default |
| `neocentromere` | whole chromosome with a neocentromere (qualitative change) | default |
| `derivative` | whole derivative chromosome | default |
| `rearranged_chromosome` | whole chromosome rearranged in place | default |

### part_group

supergroup of the part

| Value | Meaning | Source |
|---|---|---|
| `original` | original chromosome material | default |
| `translocated` | translocated material (balanced or unbalanced translocation) | default |
| `inserted` | inserted material (foreign or unknown) | default |
| `rearranged` | rearranged material (inverted) | default |
| `multiplied` | multiplied material (duplicated, triplicated or more) | default |
| `deleted` | deleted material | default |
| `whole_chromosome` | whole chromosome picked by its kind (ring, dicentric ...) | default |

## Descriptor rules

| Descriptor | Tag | Source |
|---|---|---|
| `translocation_balanced` | `event=t;product=derivative;role=partner;chromosomes=2;centromeres=1;arms=segment;balance=balanced;copy=neutral;shape=linear;group=exchange;detail=t_balanced` | default |
| `derivative_chrom::translocation` | `event=t;product=derivative;role=partner;chromosomes=2;centromeres=1;arms=segment;balance=unbalanced;copy=mixed;shape=linear;group=exchange;detail=der_t` | default |
| `derivative_chrom::whole_arm_translocation` | `event=t;product=derivative;role=partner;chromosomes=2;centromeres=1;arms=whole;balance=unbalanced;copy=mixed;shape=linear;group=exchange;detail=der_t_whole_arm` | default |
| `translocation` | `event=t;product=derivative;role=partner;chromosomes=2;centromeres=1;balance=unknown;copy=unknown;shape=linear;group=exchange;detail=t` | default |
| `translocation_robertsonian` | `event=rob;product=derivative;chromosomes=2;centromeres=1;arms=whole;balance=unbalanced;copy=loss;shape=linear;group=exchange;detail=rob` | default |
| `derivative_chrom::translocation_robertsonian` | `event=rob;product=derivative;chromosomes=2;centromeres=1;arms=whole;balance=unbalanced;copy=loss;shape=linear;group=exchange;detail=der_rob` | default |
| `insertion_chrom::donor_chrom` | `event=ins;product=derivative;role=donor;chromosomes=1;centromeres=1;copy=loss;shape=linear;group=exchange;detail=ins_donor` | default |
| `insertion_chrom::recipiant_chrom` | `event=ins;product=derivative;role=recipient;chromosomes=2;centromeres=1;copy=gain;shape=linear;group=exchange;detail=ins_recipient` | default |
| `derivative_chrom::insertion_recipiant_chrom` | `event=ins;product=derivative;role=recipient;chromosomes=2;centromeres=1;balance=unbalanced;copy=gain;shape=linear;group=exchange;detail=der_ins_recipient` | default |
| `inversion` | `event=inv;product=rearranged;chromosomes=1;centromeres=1;arms=segment;balance=balanced;copy=neutral;shape=linear;group=intrachromosomal;detail=inv` | default |
| `insertion` | `event=ins;product=rearranged;chromosomes=1;centromeres=1;balance=balanced;copy=neutral;shape=linear;group=intrachromosomal;detail=ins` | default |
| `deletion` | `event=del;product=rearranged;chromosomes=1;centromeres=1;balance=unbalanced;copy=loss;shape=linear;group=copy_change;detail=del` | default |
| `duplication` | `event=dup;product=rearranged;chromosomes=1;centromeres=1;balance=unbalanced;copy=gain;shape=linear;group=copy_change;detail=dup` | default |
| `triplication` | `event=trp;product=rearranged;chromosomes=1;centromeres=1;balance=unbalanced;copy=gain;shape=linear;group=copy_change;detail=trp` | default |
| `quadruplication` | `event=qdp;product=rearranged;chromosomes=1;centromeres=1;balance=unbalanced;copy=gain;shape=linear;group=copy_change;detail=qdp` | default |
| `homogeneously_staining_region` | `event=hsr;product=rearranged;chromosomes=1;centromeres=1;balance=unbalanced;copy=amplification;shape=linear;material=unknown;group=copy_change;detail=hsr` | default |
| `isometric_chrom` | `event=i;product=isochromosome;chromosomes=1;centromeres=1;arms=whole;balance=unbalanced;copy=mixed;shape=linear;group=centromere;detail=i` | default |
| `ider::isochrom::der` | `event=ider;product=isochromosome;centromeres=1;balance=unbalanced;copy=mixed;shape=linear;group=centromere;detail=ider` | default |
| `derivative_chrom::isometric_chrom` | `event=i;product=isochromosome;chromosomes=1;centromeres=1;balance=unbalanced;copy=mixed;shape=linear;group=centromere;detail=der_i` | default |
| `concentric_chrom::dicentric_chrom::isometric_chrom` | `event=idic;product=isochromosome;chromosomes=1;centromeres=2;balance=unbalanced;copy=mixed;shape=linear;group=centromere;detail=idic` | default |
| `centric_chrom::dicentric_chrom` | `event=dic;product=dicentric;chromosomes=2;centromeres=2;balance=unbalanced;copy=mixed;shape=linear;group=centromere;detail=dic` | default |
| `centric_chrom_tri` | `event=trc;product=tricentric;chromosomes=3+;centromeres=3;balance=unbalanced;copy=mixed;shape=linear;group=centromere;detail=trc` | default |
| `telomeric_association` | `event=tas;product=dicentric;chromosomes=2;centromeres=2;copy=neutral;shape=linear;group=centromere;detail=tas` | default |
| `ring_chrom` | `event=r;product=ring;chromosomes=1;centromeres=1;balance=unbalanced;copy=loss;shape=ring;group=centromere;detail=r` | default |
| `ring_chrom::dicentric_chrom` | `event=dicr;product=ring;centromeres=2;balance=unbalanced;copy=mixed;shape=ring;group=centromere;detail=dicr` | default |
| `fission_centromere` | `event=fis;product=fragment;chromosomes=1;centromeres=1;copy=neutral;shape=linear;group=centromere;detail=fis` | default |
| `additional_material` | `event=add;product=derivative;chromosomes=1;centromeres=1;balance=unbalanced;copy=unknown;shape=linear;material=unknown;group=unidentified;detail=add` | default |
| `derivative_chrom` | `event=der;product=derivative;centromeres=1;balance=unknown;copy=unknown;shape=linear;group=unidentified;detail=der` | default |
| `recombinate_chrom` | `event=rec;product=derivative;centromeres=1;balance=unbalanced;copy=mixed;shape=linear;group=exchange;detail=rec` | default |
| `neocentric_chrom` | `event=neo;product=rearranged;centromeres=1;balance=unbalanced;copy=unknown;shape=linear;group=centromere;detail=neo` | default |
| `ring_chrom::tricentric_chrom` | `event=trcr;product=ring;centromeres=3;balance=unbalanced;copy=mixed;shape=ring;group=centromere;detail=trcr` | default |
| `fragile` | `event=fra;product=rearranged;chromosomes=1;centromeres=1;copy=neutral;shape=linear;group=intrachromosomal;detail=fra` | default |

## Pattern rules

None. Add them in a rules file (below).

## Adding your own tags

Write a tab-separated file with the columns `rule`, `match`, `key`, `value`, `description` and pass it
to CytoConverter (`tag_rules = "my_tags.tsv"`, or `main.R --tag-rules my_tags.tsv`). Its rows add to
the defaults; a descriptor row for a key the defaults set replaces that value.

| rule | match | key | value | description |
|---|---|---|---|---|
| vocabulary | | fusion_gene | | named gene fusion |
| vocabulary | | fusion_gene | BCR_ABL1 | BCR::ABL1 |
| pattern | `t\(9;22\)\(q34;q11` | fusion_gene | BCR_ABL1 | Philadelphia translocation |
| descriptor | deletion | copy | loss | (replaces the default) |

Keys and values may use letters, digits and `_ + . -`. Every pair a rule sets must be declared as
vocabulary (by the defaults or by you); loading stops and lists the rows at fault otherwise.
`main.R --tag-doc tags.md` writes this document for the rules in use.
To keep your rules for every run, `main.R --add-tags my_tags.tsv` saves them into
`modules/fusion_tag_rules.tsv`; `main.R --reset-tags --confirm` puts back the original rules
(kept in `modules/fusion_tag_rules_default.tsv`) and your saved rules are lost.

## Graph colours

The fusion graph and the ideograms colour each rebuilt chromosome by one key: `detail` by default,
one value per legacy fusion type, each in the colour family of its group (exchange violet and blue,
intrachromosomal green, copy change yellow, centromere red and orange, unidentified grey).
`main.R --color-by group` shows the five groups, `--color-by event` or any key another level, and
`--color-by type` the legacy fusion types. Colours set here:

| Key | Value | Colour | Source |
|---|---|---|---|
| detail | `t_balanced` | `#285eac` | default |
| detail | `der_t` | `#4b72df` | default |
| detail | `der_t_whole_arm` | `#2642d2` | default |
| detail | `t` | `#7974e4` | default |
| detail | `rob` | `#3f30af` | default |
| detail | `der_rob` | `#814fe0` | default |
| detail | `ins_donor` | `#8134d1` | default |
| detail | `ins_recipient` | `#bf72e2` | default |
| detail | `der_ins_recipient` | `#972eac` | default |
| detail | `rec` | `#dd4edc` | default |
| detail | `inv` | `#2caf64` | default |
| detail | `ins` | `#44e2bf` | default |
| detail | `fra` | `#2ec5d4` | default |
| detail | `del` | `#ba7b23` | default |
| detail | `dup` | `#ecb83a` | default |
| detail | `trp` | `#deb526` | default |
| detail | `qdp` | `#ebdb60` | default |
| detail | `hsr` | `#b6b125` | default |
| detail | `i` | `#ad2e28` | default |
| detail | `der_i` | `#df534b` | default |
| detail | `ider` | `#d03d2d` | default |
| detail | `idic` | `#e28071` | default |
| detail | `dic` | `#ac3f28` | default |
| detail | `trc` | `#dd6a4b` | default |
| detail | `tas` | `#cf552e` | default |
| detail | `r` | `#e5906b` | default |
| detail | `dicr` | `#ab5329` | default |
| detail | `trcr` | `#dc814b` | default |
| detail | `fis` | `#cd6e2e` | default |
| detail | `neo` | `#e4a269` | default |
| detail | `add` | `#606060` | default |
| detail | `der` | `#9e9e9e` | default |
| group | `exchange` | `#5b6ee1` | default |
| group | `intrachromosomal` | `#14b39a` | default |
| group | `copy_change` | `#e99a1c` | default |
| group | `centromere` | `#e5603a` | default |
| group | `unidentified` | `#9a9a9a` | default |
| balance | `balanced` | `#5b6ee1` | default |
| balance | `unbalanced` | `#e99a1c` | default |
| balance | `unknown` | `#9a9a9a` | default |
| copy | `neutral` | `#14b39a` | default |
| copy | `loss` | `#3c8ce7` | default |
| copy | `gain` | `#e8505b` | default |
| copy | `amplification` | `#b0408a` | default |
| copy | `mixed` | `#e99a1c` | default |
| copy | `unknown` | `#9a9a9a` | default |
| shape | `linear` | `#5b6ee1` | default |
| shape | `ring` | `#14b39a` | default |
| material | `identified` | `#5b6ee1` | default |
| material | `unknown` | `#9a9a9a` | default |
| part | `original` | `#cdcdcd` | default |
| part | `translocated_balanced` | `#4f6cf0` | default |
| part | `translocated_unbalanced` | `#8ea8f8` | default |
| part | `foreign` | `#2fae6e` | default |
| part | `unknown` | `#9a9a9a` | default |
| part | `inverted` | `#1196c2` | default |
| part | `duplicated` | `#e9a82a` | default |
| part | `triplicated` | `#ee6a3c` | default |
| part | `quadruplicated` | `#d0488a` | default |
| part | `amplified` | `#6b4fa0` | default |
| part | `deleted` | `#4a4a4a` | default |
| part | `ring` | `#9b5de5` | default |
| part | `dicentric` | `#00a3a3` | default |
| part | `tricentric` | `#00727a` | default |
| part | `isochromosome` | `#e86fb0` | default |
| part | `fragment` | `#8d6e63` | default |
| part | `neocentromere` | `#a4b52a` | default |
| part | `derivative` | `#5c6bc0` | default |
| part | `rearranged_chromosome` | `#78909c` | default |
| part_group | `original` | `#cdcdcd` | default |
| part_group | `translocated` | `#4f6cf0` | default |
| part_group | `inserted` | `#2fae6e` | default |
| part_group | `rearranged` | `#1196c2` | default |
| part_group | `multiplied` | `#ee6a3c` | default |
| part_group | `deleted` | `#4a4a4a` | default |
| part_group | `whole_chromosome` | `#9b5de5` | default |

Values without a colour take the palette in the order the vocabulary declares them, so a value
keeps its colour in every cohort; a chromosome without the key is grey (`none`).

To change colours write a tab-separated file with the columns `key`, `value`, `color` (a name or
`#RRGGBB`), and use it for one run with `main.R --colors my_colors.tsv`, or keep it with
`main.R --save-colors my_colors.tsv`. In R: `set_fusion_colors(c(exchange = "#1b9e77"), key = "group")`
(this session) or with `save = TRUE` (every run). `main.R --reset-colors --confirm` or
`reset_fusion_colors(confirm = TRUE)` puts back the original colours and your saved colours are lost.
