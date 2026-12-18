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
| `der` | derivative chromosome named by more than one change | default |
| `rob` | Robertsonian translocation | default |
| `rec` | recombinant chromosome | default |
| `fra` | fragile site | default |
| `neo` | neocentric chromosome (new centromere) | default |
| `trcr` | tricentric ring chromosome | default |

### product

kind of chromosome it produced

| Value | Meaning | Source |
|---|---|---|
| `derivative` | structurally rearranged chromosome with one centromere | default |
| `isochromosome` | mirror-image chromosome | default |
| `dicentric` | chromosome with two centromeres | default |
| `tricentric` | chromosome with three centromeres | default |
| `ring` | ring chromosome | default |
| `fragment` | centric or acentric fragment | default |
| `rearranged` | chromosome rearranged in place | default |

### role

part the chromosome plays in a two-chromosome event

| Value | Meaning | Source |
|---|---|---|
| `partner` | one of the chromosomes exchanging material | default |
| `donor` | loses the inserted piece | default |
| `recipient` | receives the inserted piece | default |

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
| `0` | none | default |
| `1` | one | default |
| `2` | two | default |
| `3` | three | default |

### arms

what a breakpoint joins: whole arms at the centromere, or arm segments

| Value | Meaning | Source |
|---|---|---|
| `whole` | joined at the centromere (q10/p10) | default |
| `segment` | joined inside an arm | default |

### balance

whether the event as written leaves copy number unchanged

| Value | Meaning | Source |
|---|---|---|
| `balanced` | no gain or loss as written | default |
| `unbalanced` | gain or loss as written | default |
| `unknown` | cannot tell | default |

### copy

copy-number effect of the chromosome

| Value | Meaning | Source |
|---|---|---|
| `neutral` | no copy change | default |
| `loss` | loss of material | default |
| `gain` | gain of material | default |
| `amplification` | many extra copies | default |
| `mixed` | gain of some material and loss of other | default |
| `unknown` | cannot tell | default |

### shape

linear or ring

| Value | Meaning | Source |
|---|---|---|
| `linear` | linear chromosome | default |
| `ring` | ring | default |

### material

whether all of the chromosome's material is identified

| Value | Meaning | Source |
|---|---|---|
| `identified` | every segment identified | default |
| `unknown` | has material of unknown origin (?) | default |

### neocentromere

whether a new centromere was written (neo)

| Value | Meaning | Source |
|---|---|---|
| `yes` | a neocentromere was written | default |

### group

supergroup of the descriptor

| Value | Meaning | Source |
|---|---|---|
| `exchange` | 1 Exchange between chromosomes | default |
| `intrachromosomal` | 2 Rearranged within one chromosome, copy-neutral | default |
| `copy_change` | 3 Copy-number change within one chromosome | default |
| `centromere` | 4 Centromere and symmetry changes | default |
| `unidentified` | 5 Partly unidentified | default |

### detail

one value per legacy fusion type: the default level of the fusion graph colours

| Value | Meaning | Source |
|---|---|---|
| `t_balanced` | balanced translocation | saved |
| `der_t` | derivative chromosome from a translocation | saved |
| `der_t_whole_arm` | derivative from a whole-arm translocation | saved |
| `t` | translocation, balance not known | saved |
| `rob` | Robertsonian translocation | saved |
| `der_rob` | derivative from a Robertsonian translocation | saved |
| `ins_donor` | chromosome that gave the inserted segment | saved |
| `ins_recipient` | chromosome that took an inserted segment | saved |
| `der_ins_recipient` | derivative that took an inserted segment | saved |
| `rec` | recombinant chromosome | saved |
| `inv` | inversion | saved |
| `ins` | insertion within one chromosome | saved |
| `fra` | fragile site | saved |
| `del` | deletion | saved |
| `dup` | duplication | saved |
| `trp` | triplication | saved |
| `qdp` | quadruplication | saved |
| `hsr` | homogeneously staining region | saved |
| `i` | isochromosome | saved |
| `der_i` | isochromosome of a derivative | saved |
| `ider` | isoderivative chromosome | saved |
| `idic` | isodicentric chromosome | saved |
| `dic` | dicentric chromosome | saved |
| `trc` | tricentric chromosome | saved |
| `tas` | telomeric association | saved |
| `r` | ring chromosome | saved |
| `dicr` | dicentric ring chromosome | saved |
| `trcr` | tricentric ring chromosome | saved |
| `fis` | centric fission | saved |
| `neo` | neocentric chromosome | saved |
| `add` | additional material of unknown origin | saved |
| `der` | derivative chromosome named by more than one change | saved |

### unmapped

descriptor with no rule: add one

| Value | Meaning | Source |
|---|---|---|
| `yes` | no descriptor rule matched | default |

## Descriptor rules

| Descriptor | Tag | Source |
|---|---|---|
| `translocation_balanced` | `event=t;product=derivative;role=partner;chromosomes=2;centromeres=1;arms=segment;balance=balanced;copy=neutral;shape=linear;group=exchange;detail=t_balanced` | default, saved |
| `derivative_chrom::translocation` | `event=t;product=derivative;role=partner;chromosomes=2;centromeres=1;arms=segment;balance=unbalanced;copy=mixed;shape=linear;group=exchange;detail=der_t` | default, saved |
| `derivative_chrom::whole_arm_translocation` | `event=t;product=derivative;role=partner;chromosomes=2;centromeres=1;arms=whole;balance=unbalanced;copy=mixed;shape=linear;group=exchange;detail=der_t_whole_arm` | default, saved |
| `translocation` | `event=t;product=derivative;role=partner;chromosomes=2;centromeres=1;balance=unknown;copy=unknown;shape=linear;group=exchange;detail=t` | default, saved |
| `translocation_robertsonian` | `event=rob;product=derivative;chromosomes=2;centromeres=1;arms=whole;balance=unbalanced;copy=loss;shape=linear;group=exchange;detail=rob` | default, saved |
| `derivative_chrom::translocation_robertsonian` | `event=rob;product=derivative;chromosomes=2;centromeres=1;arms=whole;balance=unbalanced;copy=loss;shape=linear;group=exchange;detail=der_rob` | default, saved |
| `insertion_chrom::donor_chrom` | `event=ins;product=derivative;role=donor;chromosomes=1;centromeres=1;copy=loss;shape=linear;group=exchange;detail=ins_donor` | default, saved |
| `insertion_chrom::recipiant_chrom` | `event=ins;product=derivative;role=recipient;chromosomes=2;centromeres=1;copy=gain;shape=linear;group=exchange;detail=ins_recipient` | default, saved |
| `derivative_chrom::insertion_recipiant_chrom` | `event=ins;product=derivative;role=recipient;chromosomes=2;centromeres=1;balance=unbalanced;copy=gain;shape=linear;group=exchange;detail=der_ins_recipient` | default, saved |
| `inversion` | `event=inv;product=rearranged;chromosomes=1;centromeres=1;arms=segment;balance=balanced;copy=neutral;shape=linear;group=intrachromosomal;detail=inv` | default, saved |
| `insertion` | `event=ins;product=rearranged;chromosomes=1;centromeres=1;balance=balanced;copy=neutral;shape=linear;group=intrachromosomal;detail=ins` | default, saved |
| `deletion` | `event=del;product=rearranged;chromosomes=1;centromeres=1;balance=unbalanced;copy=loss;shape=linear;group=copy_change;detail=del` | default, saved |
| `duplication` | `event=dup;product=rearranged;chromosomes=1;centromeres=1;balance=unbalanced;copy=gain;shape=linear;group=copy_change;detail=dup` | default, saved |
| `triplication` | `event=trp;product=rearranged;chromosomes=1;centromeres=1;balance=unbalanced;copy=gain;shape=linear;group=copy_change;detail=trp` | default, saved |
| `quadruplication` | `event=qdp;product=rearranged;chromosomes=1;centromeres=1;balance=unbalanced;copy=gain;shape=linear;group=copy_change;detail=qdp` | default, saved |
| `homogeneously_staining_region` | `event=hsr;product=rearranged;chromosomes=1;centromeres=1;balance=unbalanced;copy=amplification;shape=linear;material=unknown;group=copy_change;detail=hsr` | default, saved |
| `isometric_chrom` | `event=i;product=isochromosome;chromosomes=1;centromeres=1;arms=whole;balance=unbalanced;copy=mixed;shape=linear;group=centromere;detail=i` | default, saved |
| `ider::isochrom::der` | `event=ider;product=isochromosome;centromeres=1;balance=unbalanced;copy=mixed;shape=linear;group=centromere;detail=ider` | default, saved |
| `derivative_chrom::isometric_chrom` | `event=i;product=isochromosome;chromosomes=1;centromeres=1;balance=unbalanced;copy=mixed;shape=linear;group=centromere;detail=der_i` | default, saved |
| `concentric_chrom::dicentric_chrom::isometric_chrom` | `event=idic;product=isochromosome;chromosomes=1;centromeres=2;balance=unbalanced;copy=mixed;shape=linear;group=centromere;detail=idic` | default, saved |
| `centric_chrom::dicentric_chrom` | `event=dic;product=dicentric;chromosomes=2;centromeres=2;balance=unbalanced;copy=mixed;shape=linear;group=centromere;detail=dic` | default, saved |
| `centric_chrom_tri` | `event=trc;product=tricentric;chromosomes=3+;centromeres=3;balance=unbalanced;copy=mixed;shape=linear;group=centromere;detail=trc` | default, saved |
| `telomeric_association` | `event=tas;product=dicentric;chromosomes=2;centromeres=2;copy=neutral;shape=linear;group=centromere;detail=tas` | default, saved |
| `ring_chrom` | `event=r;product=ring;chromosomes=1;centromeres=1;balance=unbalanced;copy=loss;shape=ring;group=centromere;detail=r` | default, saved |
| `ring_chrom::dicentric_chrom` | `event=dicr;product=ring;centromeres=2;balance=unbalanced;copy=mixed;shape=ring;group=centromere;detail=dicr` | default, saved |
| `fission_centromere` | `event=fis;product=fragment;chromosomes=1;centromeres=1;copy=neutral;shape=linear;group=centromere;detail=fis` | default, saved |
| `additional_material` | `event=add;product=derivative;chromosomes=1;centromeres=1;balance=unbalanced;copy=unknown;shape=linear;material=unknown;group=unidentified;detail=add` | default, saved |
| `derivative_chrom` | `event=der;product=derivative;centromeres=1;balance=unknown;copy=unknown;shape=linear;group=unidentified;detail=der` | default, saved |
| `recombinate_chrom` | `event=rec;product=derivative;centromeres=1;balance=unbalanced;copy=mixed;shape=linear;group=exchange;detail=rec` | default, saved |
| `neocentric_chrom` | `event=neo;product=rearranged;centromeres=1;balance=unbalanced;copy=unknown;shape=linear;group=centromere;detail=neo` | default, saved |
| `ring_chrom::tricentric_chrom` | `event=trcr;product=ring;centromeres=3;balance=unbalanced;copy=mixed;shape=ring;group=centromere;detail=trcr` | default, saved |
| `fragile` | `event=fra;product=rearranged;chromosomes=1;centromeres=1;copy=neutral;shape=linear;group=intrachromosomal;detail=fra` | default, saved |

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
| detail | `t_balanced` | `#1855aa` | default |
| detail | `der_t` | `#446de4` | default |
| detail | `der_t_whole_arm` | `#1e30d2` | default |
| detail | `t` | `#7770eb` | default |
| detail | `rob` | `#3718aa` | default |
| detail | `der_rob` | `#7f44e4` | default |
| detail | `ins_donor` | `#7d1ed2` | default |
| detail | `ins_recipient` | `#c470eb` | default |
| detail | `der_ins_recipient` | `#9318aa` | default |
| detail | `rec` | `#e444e4` | default |
| detail | `inv` | `#0fb361` | default |
| detail | `ins` | `#39efc9` | default |
| detail | `fra` | `#12cdde` | default |
| detail | `del` | `#bd7905` | default |
| detail | `dup` | `#fac02e` | default |
| detail | `trp` | `#eabc06` | default |
| detail | `qdp` | `#fbe960` | default |
| detail | `hsr` | `#bdb705` | default |
| detail | `i` | `#aa1818` | default |
| detail | `der_i` | `#e44a44` | default |
| detail | `ider` | `#d22d1e` | default |
| detail | `idic` | `#eb8070` | default |
| detail | `dic` | `#aa3118` | default |
| detail | `trc` | `#e46644` | default |
| detail | `tas` | `#d24c1e` | default |
| detail | `r` | `#eb9570` | default |
| detail | `dicr` | `#aa4a18` | default |
| detail | `trcr` | `#e48144` | default |
| detail | `fis` | `#d26a1e` | default |
| detail | `neo` | `#eba970` | default |
| detail | `add` | `#595959` | default |
| detail | `der` | `#9e9e9e` | default |
| group | `exchange` | `#6a4ce2` | default |
| group | `intrachromosomal` | `#00b894` | default |
| group | `copy_change` | `#f2a600` | default |
| group | `centromere` | `#a84a1a` | default |
| group | `unidentified` | `#8a8a8a` | default |
| balance | `balanced` | `#6a4ce2` | default |
| balance | `unbalanced` | `#f2a600` | default |
| balance | `unknown` | `#8a8a8a` | default |
| copy | `neutral` | `#00b894` | default |
| copy | `loss` | `#257de0` | default |
| copy | `gain` | `#ec4647` | default |
| copy | `amplification` | `#a3306a` | default |
| copy | `mixed` | `#f2a600` | default |
| copy | `unknown` | `#8a8a8a` | default |
| shape | `linear` | `#6a4ce2` | default |
| shape | `ring` | `#00b894` | default |
| material | `identified` | `#6a4ce2` | default |
| material | `unknown` | `#8a8a8a` | default |

Values without a colour take the palette in the order the vocabulary declares them, so a value
keeps its colour in every cohort; a chromosome without the key is grey (`none`).

To change colours write a tab-separated file with the columns `key`, `value`, `color` (a name or
`#RRGGBB`), and use it for one run with `main.R --colors my_colors.tsv`, or keep it with
`main.R --save-colors my_colors.tsv`. In R: `set_fusion_colors(c(exchange = "#1b9e77"), key = "group")`
(this session) or with `save = TRUE` (every run). `main.R --reset-colors --confirm` or
`reset_fusion_colors(confirm = TRUE)` puts back the original colours and your saved colours are lost.
