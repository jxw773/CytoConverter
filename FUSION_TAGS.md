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
| detail | `t_balanced` | `#3b69ad` | default |
| detail | `der_t` | `#567ad8` | default |
| detail | `der_t_whole_arm` | `#3455d0` | default |
| detail | `t` | `#7c7bdc` | default |
| detail | `rob` | `#4a46b1` | default |
| detail | `der_rob` | `#845ed9` | default |
| detail | `ins_donor` | `#854acd` | default |
| detail | `ins_recipient` | `#ba79d9` | default |
| detail | `der_ins_recipient` | `#9a44ac` | default |
| detail | `rec` | `#d55dd4` | default |
| detail | `inv` | `#45ad6c` | default |
| detail | `ins` | `#58d6b8` | default |
| detail | `fra` | `#3fbfcc` | default |
| detail | `del` | `#b78039` | default |
| detail | `dup` | `#dfb24d` | default |
| detail | `trp` | `#d3af41` | default |
| detail | `qdp` | `#dccf69` | default |
| detail | `hsr` | `#b1ad40` | default |
| detail | `i` | `#b0433a` | default |
| detail | `der_i` | `#d86057` | default |
| detail | `ider` | `#cc4f3f` | default |
| detail | `idic` | `#da8375` | default |
| detail | `dic` | `#ae4f3b` | default |
| detail | `trc` | `#d67257` | default |
| detail | `tas` | `#ca6140` | default |
| detail | `r` | `#df8e6b` | default |
| detail | `dicr` | `#ac5f3c` | default |
| detail | `trcr` | `#d38557` | default |
| detail | `fis` | `#c87542` | default |
| detail | `neo` | `#de9d64` | default |
| detail | `add` | `#6a6a6a` | default |
| detail | `der` | `#9e9e9e` | default |
| group | `exchange` | `#7363d8` | default |
| group | `intrachromosomal` | `#41b092` | default |
| group | `copy_change` | `#db9f3f` | default |
| group | `centromere` | `#ab5f3d` | default |
| group | `unidentified` | `#8c8c8c` | default |
| balance | `balanced` | `#7363d8` | default |
| balance | `unbalanced` | `#db9f3f` | default |
| balance | `unknown` | `#8c8c8c` | default |
| copy | `neutral` | `#41b092` | default |
| copy | `loss` | `#4585d4` | default |
| copy | `gain` | `#de5d59` | default |
| copy | `amplification` | `#a84d77` | default |
| copy | `mixed` | `#db9f3f` | default |
| copy | `unknown` | `#8c8c8c` | default |
| shape | `linear` | `#7363d8` | default |
| shape | `ring` | `#41b092` | default |
| material | `identified` | `#7363d8` | default |
| material | `unknown` | `#8c8c8c` | default |
| part | `original` | `#c8c8c8` | default |
| part | `translocated_balanced` | `#5171d9` | default |
| part | `translocated_unbalanced` | `#7f9fe0` | default |
| part | `foreign` | `#4a935c` | default |
| part | `unknown` | `#9a9a9a` | default |
| part | `inverted` | `#1f9bb0` | default |
| part | `duplicated` | `#c4973d` | default |
| part | `triplicated` | `#d3603f` | default |
| part | `quadruplicated` | `#b34376` | default |
| part | `amplified` | `#6f5398` | default |
| part | `deleted` | `#555555` | default |
| part_group | `original` | `#c8c8c8` | default |
| part_group | `translocated` | `#5171d9` | default |
| part_group | `inserted` | `#4a935c` | default |
| part_group | `rearranged` | `#1f9bb0` | default |
| part_group | `multiplied` | `#d3603f` | default |
| part_group | `deleted` | `#555555` | default |

Values without a colour take the palette in the order the vocabulary declares them, so a value
keeps its colour in every cohort; a chromosome without the key is grey (`none`).

To change colours write a tab-separated file with the columns `key`, `value`, `color` (a name or
`#RRGGBB`), and use it for one run with `main.R --colors my_colors.tsv`, or keep it with
`main.R --save-colors my_colors.tsv`. In R: `set_fusion_colors(c(exchange = "#1b9e77"), key = "group")`
(this session) or with `save = TRUE` (every run). `main.R --reset-colors --confirm` or
`reset_fusion_colors(confirm = TRUE)` puts back the original colours and your saved colours are lost.
