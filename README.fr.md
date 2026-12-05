# gpu-pcf-conjectures (en français)

[![DOI](https://img.shields.io/badge/DOI-10.5281%2Fzenodo.24485588-blue.svg)](https://doi.org/10.5281/zenodo.24485588)

DOI de toutes les versions (toujours la dernière) : [10.5281/zenodo.24485588](https://doi.org/10.5281/zenodo.24485588). Version 2.1.0 (démonstration de A½) : [10.5281/zenodo.24855092](https://doi.org/10.5281/zenodo.24855092). Version 2.0.0 (démonstration de A) : [10.5281/zenodo.24847539](https://doi.org/10.5281/zenodo.24847539). Version 1.3.1 : [10.5281/zenodo.24840622](https://doi.org/10.5281/zenodo.24840622). Version 1.3.0 : [10.5281/zenodo.24839169](https://doi.org/10.5281/zenodo.24839169). Version 1.2.0 : [10.5281/zenodo.24644845](https://doi.org/10.5281/zenodo.24644845). Version 1.1.0 : [10.5281/zenodo.24633640](https://doi.org/10.5281/zenodo.24633640). Version 1.0.0 : [10.5281/zenodo.24485589](https://doi.org/10.5281/zenodo.24485589).

**A est démontrée (4 décembre 2026).** 1/(π − 3) = 7 + 2/(31 + 72/(69 + 450/(121 + ⋯))) est désormais un théorème : voir [Démonstration de A](#démonstration-de-a-4-décembre-2026). La démonstration a aussi sa propre fiche, comme prépublication : [10.5281/zenodo.24855297](https://doi.org/10.5281/zenodo.24855297).

**A½ est démontrée (5 décembre 2026).** Le décalage de A proposé par Henri Cohen, 1/(5 − 4√2 · log(1 + √2)) = 69 + 288/(193 + 3200/(373 + ⋯)), est aussi un théorème, par la même méthode : voir [plus bas](#la-fraction-décalée-dhenri-cohen-démontrée-le-5-décembre-2026).

Trois fractions continues polynomiales trouvées par une recherche sur GPU. Chacune coïncide avec une forme close sur environ 220 chiffres, et aucune ne figure dans les références et la base de données que nous avons consultées. Les trois sont maintenant démontrées.

**Mise à jour (28 novembre 2026).** B et B' sont maintenant **démontrées** : ce sont les cas k = 2 et k = 3 d'une famille infinie qui vient de la fraction continue d'Euler d'une série simple (voir [plus bas](#mise-à-jour--b-et-b-sont-démontrées-une-famille-infinie)). A, pour 1/(π − 3), n'a pas cette structure ; elle a été démontrée le 4 décembre 2026 par une autre méthode (voir [plus bas](#démonstration-de-a-4-décembre-2026)). Question sur MathOverflow : [Are these continued fractions known?](https://mathoverflow.net/questions/518279)

**Note sur la conjecture (4 décembre 2026, avant la démonstration).** Une courte note sur A (énoncé, vérification à 912 chiffres après 1 000 termes, vérifications de nouveauté, la famille démontrée derrière B et B'), en français : [note/EL_HMISSI_conjecture_pi_note_fr.pdf](note/EL_HMISSI_conjecture_pi_note_fr.pdf) (source [note/note_pi_fr.tex](note/note_pi_fr.tex)), et en anglais : [note/EL_HMISSI_conjecture_pi_note.pdf](note/EL_HMISSI_conjecture_pi_note.pdf) (source [note/note_pi.tex](note/note_pi.tex)).

Auteur : Maher EL HMISSI ([Maher75017](https://github.com/Maher75017)), novembre 2026. Code de recherche et analyse écrits avec l'aide de Claude (Anthropic). English: [README.md](README.md).

Convention (celle de la Ramanujan Machine et de LIReC) : V = a(0) + b(1)/(a(1) + b(2)/(a(2) + b(3)/(a(3) + ...))).

## Les trois formules

| | a(n) | b(n) | Valeur | Statut |
| --- | --- | --- | --- | --- |
| **A** | 7n² + 17n + 7 | 2n²(2n − 1)² | 1 / (π − 3) | démontrée (4 décembre 2026) |
| **B** | 10n² + 11n + 4 | −4n²(2n − 1)² | 2 / (3 ln 3 − 4 ln 2) = 2 / ln(27/16) | démontrée (famille, k = 2) |
| **B'** | 20n² + 26n + 9 | −9n²(2n − 1)² | 3 / (10 ln 2 − 6 ln 3) = 3 / ln(1024/729) | démontrée (famille, k = 3) |

`python3 verifier_formules.py` (besoin de `mpmath`) calcule chaque fraction en entiers exacts avec 1 500 puis 3 000 termes : les trois coïncident avec leur forme close sur 219 à 220 chiffres, et les deux profondeurs concordent.

**Correction.** Nous avions écrit qu'aucune n'est une série classique déguisée, parce que les dénominateurs q(n) des réduites ont de grands facteurs premiers. Ce test était incomplet : pour B et B', ce sont les numérateurs p(n) qui n'ont que de petits facteurs premiers, la signature de la fraction continue d'Euler d'une série, et c'est ainsi qu'elles sont démontrées plus bas. Pour A, p(n) et q(n) ont tous deux de grands facteurs premiers (p(3) = 3² × 5 × 7 × 6 311 ; q(3) = 3 × 93 827).

## Démonstration de A (4 décembre 2026)

A est démontrée : p(n)/q(n) → 1/(π − 3). Démonstration : [note/EL_HMISSI_proof_pi_fr.pdf](note/EL_HMISSI_proof_pi_fr.pdf) (en français, source [note/proof_pi_fr.tex](note/proof_pi_fr.tex)) ; version anglaise, qui fait référence : [note/EL_HMISSI_proof_pi.pdf](note/EL_HMISSI_proof_pi.pdf) ([note/proof_pi.tex](note/proof_pi.tex)). Fiche à part, comme prépublication (les deux PDF) : [10.5281/zenodo.24855297](https://doi.org/10.5281/zenodo.24855297).

La démonstration comporte cinq étapes (θ = z d/dz) :

1. Π(n) = 4ⁿ p(n)/(2n + 1)! et Q(n) = 4ⁿ q(n)/(2n + 1)! vérifient une récurrence qui équivaut à une équation différentielle d'ordre trois L₃Y = 0 pour leurs séries génératrices.
2. L₃ se factorise : (4z + 7) L₃ = (1 − θ) L₂, avec L₂ d'ordre 2.
3. Avec s = √(1 − 8z), la série génératrice de Π(n) est la fonction algébrique (9 + 6s − s²)/(2s⁵) · √((3 − s)/(1 + s)).
4. Celle de Q(n) s'en déduit par variation des constantes, avec Φ(x) = arctan x + (7x³ + 15x)/(7x⁴ + 18x² + 3). π entre par arctan 1 = π/4 et arctan(+∞) = π/2 en z = 0.
5. Près de z = 1/8, les deux se comportent comme une constante fois (1 − 8z)^(−5/2), avec les constantes 9√3/2 et (9√3/2)(π − 3). L'analyse de singularité (Flajolet–Odlyzko) donne p(n)/q(n) → 1/(π − 3).

Les vérifications sont dans [proof/](proof/) :

- `check_identities.py` : toutes les identités de la note, en arithmétique exacte (SymPy) ;
- `check_series.py` : les formes closes redonnent exactement Π(n) et Q(n) pour n ≤ 44, sans aucune équation différentielle ;
- `check_direct_L3.py` : L₃F = 0 directement, sans la factorisation ;
- `check_numerics.py` : les branches (intégration numérique) et les deux constantes, calculées à partir des seules suites (besoin de scipy).

Observé, mais pas utilisé dans la démonstration : Π(n) = 7, 146, 2082, 25244, … sont des entiers (vérifié pour n ≤ 400). Les calculs et une partie de l'analyse ont été faits avec l'aide de Claude (Anthropic).

## Mise à jour : B et B' sont démontrées (une famille infinie)

Pour tout réel k > 1,

- a(n) = 2(k² + 1)n² + (3k² − 1)n + k², b(n) = −k²n²(2n − 1)², a(0) = k²,
- V = k / L_k, avec L_k = (k − 1) ln(k − 1) + (k + 1) ln(k + 1) − 2k ln k = Σ_{m≥1} 1 / (m(2m − 1) k^(2m−1)).

k = 2 donne B (L₂ = ln(27/16)), k = 3 donne B' (L₃ = ln(1024/729)), k = 4 donne 4 / ln(84375/65536) avec a(n) = 34n² + 47n + 16, et ainsi de suite.

**Démonstration.** Les termes t_m = 1 / (m(2m − 1)k^(2m−1)) de la série ont pour rapport r_m = t_(m+1)/t_m = m(2m − 1) / (k²(m + 1)(2m + 1)). La fraction continue d'Euler donne S = t₁ / (1 − r₁/(1 + r₁ − r₂/(1 + r₂ − ⋯))) avec t₁ = 1/k, donc V = k/S = k²(1 − r₁/(1 + r₁ − ⋯)). La transformation d'équivalence par c_n = k²(n + 1)(2n + 1) la met sous la forme a(n) = c_n(1 + r_n) et b(n) = −r_n c_(n−1) c_n, qui sont exactement les polynômes ci-dessus, avec a(0) = c₀ = k². La série converge pour k > 1 et la fraction continue gagne environ log₁₀(k²) chiffres par terme (pour k = 1, elle tend encore vers 1/ln 4, lentement).

`python3 verifier_famille.py` (moins d'une seconde) vérifie la valeur sur environ 128 chiffres pour k = 2 … 100 et pour k = 5/2, √2 et π, la structure d'Euler en arithmétique exacte pour k = 2 … 20 et n ≤ 200, et la série.

**Ce que cela veut dire.** B et B' sont des conséquences élémentaires d'une méthode classique (Euler, 1748) : elles ne sont pas nouvelles au sens profond, et nous n'avions pas repéré la famille avant cette mise à jour. A ne rentre pas dans ce cadre : pas de « queues » polynomiales de degré 2, numérateurs p(n) à grands facteurs premiers (les plus grands : 73, 347, 6 311, 27 953, … contre 3, 5, 7, 7, … pour B), et aucune combinaison u·p(n) + v·q(n) avec |u|, |v| ≤ 12 n'a que de petits facteurs premiers. A était la question ouverte ; elle est démontrée par une autre méthode (voir [Démonstration de A](#démonstration-de-a-4-décembre-2026)). La famille et son identification avec la fraction continue d'Euler ont été trouvées avec l'aide de Claude.

## La fraction décalée d'Henri Cohen (démontrée le 5 décembre 2026)

Sur MathOverflow (28 novembre 2026), Henri Cohen a confirmé qu'il ne connaît pas A, et a signalé que le décalage désormais standard n → n + 1/2 transforme A en une fraction continue pour log(1+√2)/√2. En coefficients entiers :

| | a(n) | b(n) | Valeur | Statut |
| --- | --- | --- | --- | --- |
| **A½** | 28n² + 96n + 69 | 32n²(2n + 1)² | 1 / (5 − 4√2 · log(1 + √2)) | démontrée (5 décembre 2026) ; A décalée, suggérée par H. Cohen |

Elle coïncide avec la forme close sur 218 chiffres (`verifier_formules.py`), et elle est démontrée par la méthode de la démonstration de A : [note/EL_HMISSI_proof_log_fr.pdf](note/EL_HMISSI_proof_log_fr.pdf) (9 pages, source LaTeX [note/proof_log_fr.tex](note/proof_log_fr.tex)) ; version anglaise : [note/EL_HMISSI_proof_log.pdf](note/EL_HMISSI_proof_log.pdf) ([note/proof_log.tex](note/proof_log.tex)).

En bref (s = √(1 − 8z), κ = 5 − 4√2 · log(1 + √2)) :

1. Π(n) = p(n − 1)/(2 · (2n)!) a pour série génératrice la fonction algébrique (9 − 6s − s²)/(4s⁵) · √((1 + s)(3 + s)/8). C'est l'autre solution algébrique de l'équation de A, celle d'exposant −1/2 en z = 0 : le décalage n → n + 1/2 la sélectionne.
2. La série génératrice de Q(n) = q(n − 1)/(2 · (2n)!) s'obtient par variation des constantes, avec argth à la place de arctan. log(1 + √2) apparaît en z = 0, par argth(1/√2) = log(1 + √2).
3. En z = 1/8, la différence des deux séries génératrices, Q − κP, est paire en s : tout le terme en (1 − 8z)^(−5/2) de Q vaut κ fois celui de P. L'analyse de singularité donne p(n)/q(n) → 1/κ.

[proof/check_A_half.py](proof/check_A_half.py) (SymPy, environ 10 s) vérifie chaque identité de la note en arithmétique exacte, y compris par une seconde voie sans variation des constantes et par les séries exactes pour n < 60, et ajoute des contrôles numériques (912 chiffres à n = 1000, branches, constantes de croissance) : 45 vérifications. Ses messages sont en anglais.

## Figures

Le fonctionnement des démonstrations de A et A½ :

```mermaid
%%{init: {"flowchart": {"wrappingWidth": 520}}}%%
flowchart TD
    R["p(n), q(n) : récurrence à trois termes"] --> N["Normaliser<br/>A : 4ⁿ p(n)/(2n+1)!   ·   A½ : p(n−1)/(2·(2n)!)"]
    N --> E["Équation différentielle linéaire pour les séries génératrices,<br/>qui se factorise en un opérateur d'ordre 2"]
    E --> G1["Numérateurs : fonction algébrique explicite de s = √(1 − 8z)"]
    E --> G2["Dénominateurs : variation des constantes<br/>arctan pour A, argth pour A½"]
    G1 --> S["Seule singularité sur le cercle |z| = 1/8 : z = 1/8<br/>(transfert de Flajolet–Odlyzko)"]
    G2 --> S
    S --> L["A : p(n)/q(n) → 1/(π − 3)<br/>A½ : p(n)/q(n) → 1/(5 − 4√2 log(1+√2))"]
```

Les figures sont légendées en anglais.

![Figure 1](figures/fig1_generating_function_3d.png)

**Figure 1.** Formule A : la série génératrice G(z) = Σ 4ⁿ p(n)/(2n+1)! zⁿ des numérateurs normalisés (forme close tirée de la démonstration), représentée par log₁₀ |G(z)| sur le plan complexe. Sur le cercle de convergence |z| = 1/8 (en pointillés), elle n'explose qu'en z = 1/8, comme (1 − 8z)^(−5/2) ; la comparaison de la constante devant ce terme avec celle des dénominateurs donne π − 3.

![Figure 2](figures/fig2_phase_portraits.png)

**Figure 2.** Portraits de phase des séries génératrices des numérateurs normalisés, (a) pour A et (b) pour A½ : la couleur est arg G(z), les traits fins sont les lignes de niveau de |G(z)|. Les deux sont analytiques dans le disque |z| < 1/8, et leur singularité dominante est z = 1/8. Pour A, il y a un second point de branchement, en z = −1.

![Figure 3](figures/fig3_convergence.png)

**Figure 3.** Nombre de chiffres exacts de la limite après n termes. Chaque terme ajoute un nombre fixe de chiffres : log₁₀ 8 pour A et A½, log₁₀ 4 pour B, log₁₀ 9 pour B′. Ce nombre est le log₁₀ du rapport des deux racines de t² = αt + β, où a(n) ≈ αn² et b(n) ≈ βn⁴.

![Figure 4](figures/fig4_large_prime_factors.png)

**Figure 4.** Chiffres du numérateur p(n) qui restent après avoir retiré tous ses facteurs premiers inférieurs à 10⁴. Pour B et B′, il ne reste rien (0 pour tout n ≤ 60) : leurs numérateurs sont des produits de petits nombres premiers, la signature de la fraction continue d'Euler d'une série. Pour A et A½, il croît à peu près linéairement avec n : leurs numérateurs ont de grands facteurs premiers, elles ne sont donc pas de ce type, d'où la nécessité d'une autre méthode.

Figures et schéma : Maher EL HMISSI. `python3 figures/make_figures.py` (numpy, matplotlib, mpmath, quelques secondes) redessine les quatre figures.

## Vérifications de nouveauté (et leurs limites)

- **Henri Cohen, « Parametric continued fractions for π², ζ(3), and other constants » (arXiv 2304.11727)**, la liste de référence des familles de bas degré : A, B et B' n'y figurent pas. Son auteur a confirmé sur MathOverflow (28 novembre 2026) qu'il ne connaît pas A. L'article ne donne aucune fraction explicite pour π (seulement la mention de familles paramétriques) ni pour log(a/b).
- **L'article de la Ramanujan Machine (Raayoni et al., Nature 2021 ; arXiv 1907.00205)** : elles ne sont pas parmi ses conjectures.
- **LIReC, la base publique de la Ramanujan Machine** (827 fractions continues, interrogée le 24 novembre 2026 avec `search/check_lirec.py`) :
  - même forme canonique : A, B, B' **absentes** ; contrôles positifs (leur conjecture 8/π² et la fraction d'Apéry pour ζ(3)) **présents** ;
  - fraction de la base dont la limite vaut (p + qV)/(r + sV), entiers jusqu'à 1 000 : **aucune** pour B et B'. Pour A, 24 fractions de la base sont dans ce cas, mais seulement parce que ce sont d'autres formules pour π, et 1/(π − 3) est une transformation de π.
- Formes canoniques LIReC (haut, bas) : A `[[8,-8,2,0,0],[49,140,79,-30,-21]]` ; B `[[-16,16,-4,0,0],[100,20,-29,-3,12]]` ; B' `[[-36,36,-9,0,0],[400,240,-124,-48,27]]`.

**Limites.** La base publique LIReC est une sélection, et la littérature sur les fractions continues est vaste. L'absence dans ces sources est un indice de nouveauté, pas une preuve. Corrections et références bienvenues. Mise à jour : B et B' ont ensuite été démontrées par la fraction continue d'Euler (voir plus haut) ; A a été démontrée le 4 décembre 2026, et A½ le 5 décembre 2026 (voir plus haut).

## Comment elles ont été trouvées

Voir le tableau de [README.md](README.md) : six recherches (environ 15 milliards de fractions sur GPU, puis des recherches ciblées sur processeur), chacune avec un contrôle positif (formules connues placées dans l'espace de recherche, par exemple celle d'Apéry pour ζ(3)) et un contrôle négatif (constantes aléatoires). A est apparue au 4ᵉ tir puis de nouveau au 5ᵉ, B au 5ᵉ, B' au 6ᵉ. Au 6ᵉ tir, nous avions écrit « aucun autre membre de cette forme » : **c'était faux**. Les cas k = 4, 5, … de la famille sont dans cet espace, mais l'étape de détection (un test en double précision que exp(m/V) est une fraction simple, m ∈ {1, 2, 3, 4, 6}) les a manqués : précision insuffisante pour k = 4, m = 5 non essayé pour k = 5, fractions trop grandes pour k ≥ 6. Une correspondance à 10 chiffres ne compte qu'après un recalcul en entiers exacts qui coïncide sur au moins 50 chiffres (80 au 6ᵉ tir, plus de 200 pour la vérification finale).

Les résultats négatifs font partie du dossier : aucune formule « à la Apéry » de degré 5 pour ζ(5) avec des coefficients jusqu'à (255, 511, 64) et |c| ≤ 32 (2ᵉ tir).

## Reproduire

Les commandes sont dans [README.md](README.md). Les messages des scripts sont en français.

## Historique

- **24 novembre 2026** : version 1.0.0, les trois formules A, B et B', vérifiées à environ 220 chiffres ([10.5281/zenodo.24485589](https://doi.org/10.5281/zenodo.24485589)).
- **28 novembre 2026** : question posée sur [MathOverflow](https://mathoverflow.net/questions/518279).
- **28 novembre 2026** : B et B' démontrées. Ce sont les cas k = 2 et k = 3 d'une famille infinie donnée par la fraction continue d'Euler. Deux erreurs de la version 1.0.0 sont corrigées. Version 1.1.0 ([10.5281/zenodo.24633640](https://doi.org/10.5281/zenodo.24633640)).
- **28 novembre 2026** : Henri Cohen écrit dans un [commentaire](https://mathoverflow.net/questions/518279#comment1354704_518279) qu'il ne connaît pas A, et suggère le décalage n → n + 1/2, qui donne A½. A½ est ajoutée au dépôt.
- **29 novembre 2026** : version 1.2.0 ([10.5281/zenodo.24644845](https://doi.org/10.5281/zenodo.24644845)), avec A½, cet historique et la citation ci-dessous.
- **4 décembre 2026** : version 1.3.0 ([10.5281/zenodo.24839169](https://doi.org/10.5281/zenodo.24839169)), avec une courte note en PDF sur A ([note/](note/)).
- **4 décembre 2026** : version 1.3.1 ([10.5281/zenodo.24840622](https://doi.org/10.5281/zenodo.24840622)), avec une version française de la note.
- **4 décembre 2026** : A démontrée. Version 2.0.0 ([10.5281/zenodo.24847539](https://doi.org/10.5281/zenodo.24847539)), avec la démonstration en anglais et en français ([note/](note/)) et ses vérifications ([proof/](proof/)).
- **5 décembre 2026** : A½, le décalage de A suggéré par Henri Cohen, démontrée par la même méthode. Version 2.1.0 ([10.5281/zenodo.24855092](https://doi.org/10.5281/zenodo.24855092)), avec la démonstration en anglais et en français ([note/](note/)) et ses vérifications ([proof/check_A_half.py](proof/check_A_half.py)).
- **5 décembre 2026** : la démonstration de A a aussi sa propre fiche Zenodo, comme prépublication avec les deux PDF ([10.5281/zenodo.24855297](https://doi.org/10.5281/zenodo.24855297)).
- **5 décembre 2026** : [figures](#figures) des séries génératrices, de la convergence et des facteurs premiers, et un schéma de la démonstration.

## Comment citer

Maher EL HMISSI, *gpu-pcf-conjectures: three continued fractions found by GPU search, all three proved*, Zenodo, 2026, [doi:10.5281/zenodo.24485588](https://doi.org/10.5281/zenodo.24485588) (toutes versions).

Le bouton **Cite this repository**, en haut à droite de cette page, donne la même référence aux formats APA et BibTeX.

## Voir aussi

[exact-exp32](https://github.com/Maher75017/exact-exp32) et [tt-erf-fp32](https://github.com/Maher75017/tt-erf-fp32) : la même approche de recherche exhaustive avec contrôles explicites.

## Licence

MIT (voir `LICENSE`).
