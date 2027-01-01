# Canal radial dans le calcul méridien (`feat/radial-channel`)

Demande de Turbo Blade Forge (tbf), validée par Sébastien : calculer un compresseur
centrifuge (roue, puis diffuseur lisse jusqu'à R3 = 1,5·R2). Aujourd'hui
`meridionalapi.h` ne sait traiter qu'un canal axial ou mixte. Le diagnostic de tbf
le montre : le gabarit centrifuge échoue sur « z = 0,035 is outside the shroud ».

## 1. Ce qui suppose z croissant aujourd'hui

| Où | Hypothèse |
|---|---|
| `detail::Wall` (`meridionalapi.h`) | un carter est une fonction r(z), z strictement croissant ; `at(z)` cherche le point par bissection en z |
| `make_case` : entrée, sortie | stations à z constant, `z_in = max(z début)`, `z_out = min(z fin)` |
| `make_case` : ordre | chaque point d'une station dure a un z plus grand que celui de la précédente |
| `make_case` : stations intermédiaires | réparties selon le z moyen des pieds, pieds mélangés en z |
| `trace_station` | le « travers » d'un point est `(r - r_hub(z)) / (r_shroud(z) - r_hub(z))` ; coupe aux carters par r(z) |
| grille : « dans le canal » | `r_hub(z) < r < r_shroud(z)` |
| `streamtube.h` (aube-à-aube) | refus si |cos φ| < 0,2 ; épaisseur radiale `dr = b / |cos φ|` |
| `BladeToBladeCurvatureSolver` | `PH = atan(dr/dz)` (division par dz/dm ≈ 0 en radial, signe perdu si z décroît) ; débit `ρ W cos β cos φ · τ · r` avec τ = b / cos φ |

**Ce qui ne le suppose pas : le cœur du solveur.** `curvaturesolver.h` et
`eqcurvaturesolver.h` intègrent l'équation d'équilibre de Novak et Hearsey (1977) le
long de quasi-orthogonales quelconques :

- φ = atan2(dr/dm, dz/dm), l'angle de la ligne de courant ;
- γ = atan2(dz/dl, dr/dl), l'inclinaison de la station sur la direction radiale ;
- la projection de la vitesse méridienne sur la normale à la station, cos(φ + γ) (débit,
  `f_mf`), et sur la station, sin(φ + γ) (termes en dVm²/dm) ;
- les termes centrifuges et de Coriolis, en dr/dl = cos γ et sin φ.

Si l'on pose s = (cos φ, sin φ) la direction de l'écoulement et q = (sin γ, cos γ)
celle de la station, alors s·n = cos(φ + γ), avec n = (cos γ, −sin γ) la normale à q.
Ces formules valent pour toute orientation, à une condition : l'écoulement traverse
toutes les stations du même côté (cos(φ + γ) > 0).

- Canal axial : φ ≈ 0 et γ ≈ 0.
- Partie radiale d'une roue centrifuge : le moyeu est en z = L, le carter en z = L − b2.
  On a donc φ = +90° et γ = −90° : cos(φ + γ) = 1, comme en axial.

Les dérivées en m et l, la courbure (double dérivation de φ ou trois points) et la
relaxation locale (rapport d'aspect, Mach méridien) sont toutes géométriques. Aucune
ne fait intervenir z en propre.

**Limite constatée après coup (3e vérification) : les stations obliques.**

- Les termes en sin(φ + γ)·d(Vm²/2)/dm et en ds/dm (`K3`, `K4`, `F3` dans
  `eqcurvaturesolver.h`) ne sont calculés que si `GridInfo::use_meridional_grad` est
  vrai. L'API ne l'active jamais : ils valent 0, et le cœur, tel qu'il tourne par
  l'API, n'intègre pas ces termes. Les formules ci-dessus valent pour toute
  orientation ; le code qui tourne ne les applique entièrement que sur des stations
  normales aux lignes de courant.
- En axial, c'est négligeable : dVm/dm est petit et les stations presque normales.
- En radial, non : Vm ∝ 1/r, donc dVm/dm ~ Vm/r. Sur le diffuseur lisse, entrée et
  sortie données par des pieds décalés de 10 % et 20 % de la longueur des carters
  (test `radial_diffuser_oblique_stations`) :

  | Décalage des pieds | cos(φ + γ) min. | Écart max. sur ρ·Vm·r | Écart des lignes de courant |
  |---|---|---|---|
  | 0 | 1 | < 1e-4 | 0 |
  | 10 % | 0,894 | 4,9 % | 1,2 % de b |
  | 20 % | 0,707 | 9,4 % | 2,3 % de b |

  Le calcul converge pourtant. Vm reste presque uniforme le long de la station au
  lieu de suivre 1/r.
- Activer l'ancien `use_meridional_grad` aggravait le résultat (12,8 % à 26,6°,
  divergence à 45°) : ce chemin expérimental était cassé, et ce défaut est antérieur à
  la branche.
- **Réparé depuis, dans `fix/meridional-gradient`** (doc/design/meridional-gradient.md).
  - L'API prend les termes par défaut quand la grille initiale a une station
    traversée sous cos 0,9 (`Options::meridional_gradient`, `Auto`) : un canal axial
    garde ses résultats au bit près.
  - L'erreur tombe à 4e-4 et 1e-3 à 21 stations, et décroît comme l'espacement des
    stations.
  - Avec les termes, l'avertissement passe à cos 0,5 (itérations lentes) ; sans eux,
    il reste à 0,9.
  - Le refus reste à 0,3.

**Conclusion : le travail est dans l'API (`make_case`) et dans l'aube-à-aube. Le cœur
méridien n'a pas été retouché dans cette branche : il n'y était exact en radial que
sur des stations normales aux lignes de courant (ci-dessus). Le gradient méridien a
été réparé ensuite.** Il est validé sur des cas radiaux (§ 4),
car il n'avait jamais tourné sur des stations axiales.

## 2. Forme de l'API proposée

### 2.1 Carters repérés par leur paramètre

- Un carter est une courbe (z, r) parcourue de l'entrée (début du paramètre) à la sortie
  (fin du paramètre). z peut rester constant ou redescendre.
- La position sur un carter est son **paramètre normalisé dans [0, 1]**. C'est la
  convention des `StationFeet` de tbf et des `HUB_SHR_SPANS` de tbs.
- En interne, `Wall` tient une table abscisse curviligne ↔ paramètre. Les stations
  intermédiaires sont réparties en **abscisse curviligne** le long de chaque carter :
  un paramètre B-spline n'est pas uniforme en longueur.
- Le moyeu et le carter extérieur doivent être orientés de la même façon. En
  parcourant le moyeu vers l'aval, le carter extérieur est à gauche. C'est vrai pour
  un canal axial (r au-dessus), pour la partie radiale d'un centrifuge (z plus petit)
  et pour une turbine centripète. C'est vérifié : sinon, `invalid_argument`.

### 2.2 Stations par leurs pieds

```cpp
/// A computing station across the channel, by its feet on the walls
struct Station
{
    double hub{};     ///< foot on the hub: its parameter normalised to [0, 1]
    double shroud{};  ///< foot on the shroud: idem
    /// Its shape from the hub to the shroud, (z, r); the segment between the
    /// feet when not given. A curve that stops short of a wall or goes
    /// beyond it is prolonged / cut there, as an edge trace.
    std::optional<Curve2d> shape;
};

struct Problem
{
    Curve2d hub, shroud;
    std::vector<BladeRow> rows;
    Inlet inlet; Gas gas; Options options;
    /// The inlet and the outlet stations; by default, see below. At the end of
    /// the struct: a positional aggregate initialisation of the fields before
    /// them still compiles.
    std::optional<Station> inlet_station;
    std::optional<Station> outlet_station;
};
```

Les champs nouveaux de `BladeRow` (§ 2.8) et d'`Options` (§ 2.7) sont eux aussi ajoutés
en fin de struct.

- **Entrée et sortie par défaut.**
  - Si les deux carters ont un z croissant (seul cas accepté aujourd'hui), on garde
    le comportement actuel : z constant en `max(z début)` et `min(z fin)`.
  - Sinon, ce sont les segments entre les bouts des carters, pieds {0, 0} et {1, 1}.
  - Ce segment suppose des carters qui commencent et finissent en face l'un de
    l'autre. S'il sort du canal (un carter commence bien avant l'autre, ou un carter
    bombé passe au-dessus du segment), il est **refusé** avec un message qui demande de
    donner la station par ses pieds. On ne le coupe pas : la coupe déplacerait la
    station sans que l'appelant le sache.
  - Ce contrôle porte sur tous les points de forme des stations dures (≈ 100 par
    station), pas seulement sur les nœuds de la grille.
- **Stations intermédiaires.**
  - Leurs pieds sont mélangés en abscisse curviligne entre les deux stations dures
    voisines.
  - Leur forme est mélangée par son écart à la corde, comme aujourd'hui.
  - Le nombre de stations par bloc suit la longueur méridienne moyenne des deux
    carters, et non plus le z moyen.

### 2.3 Bords des aubes

- `BladeRow::le_trace` / `te_trace` restent les traces méridiennes réelles (radiales,
  inclinées ou courbes).
- `trace_station` cherche les intersections de la trace, prolongée à ses deux bouts,
  avec les polylignes échantillonnées des carters (puis les affine par bissection sur
  la courbe). Elle n'utilise plus r(z).
- Le bout « moyeu » de la trace est celui qui coupe le moyeu.
- `z_le` / `z_te` (sans trace) restent acceptés. Ils deviennent la station de la droite
  z = cte, et sont refusés si un carter coupe cette droite plus d'une fois.
- `BladeRow::le` / `te` (`std::optional<Station>`, en fin de structure) : un bord
  donné par ses pieds (ou une forme), sans trace. C'est le repli de tbf quand une
  trace est inutilisable : en radial, la droite z = cte est refusée, la station entre
  les pieds du bord ne l'est pas. Une trace et des pieds ensemble sont refusés.
- **Un BF sur la fin du canal** (trace dont les deux bouts sont sur les fins des
  carters à 1e-6 près, ou pieds {1, 1}) : sa station est la sortie, une seule station.
  C'est le gabarit centrifuge de tbf non prolongé, carters arrêtés à R2 sur le BF.
  Une sortie donnée ailleurs est refusée, avec un message qui nomme la rangée.
- **Un BA sur le début du canal** est refusé (message nommant la rangée et le
  remède). La station du BA a besoin d'une station amont : sa rothalpie et son r·Vu
  viennent de i1 − 1 (`eq_massflow_blade_direct`). Avec i1 = 0, c'est une lecture
  hors de la grille (`g(-1, j)`), un comportement indéfini ; l'essai, avant le refus,
  divergeait en 18 itérations. `curvature_solver` refuse aussi i1 < 1, pour les
  appelants qui construisent `SolverCase` sans l'API.
- **Tolérance des bords sur les fins du canal :** 1e-4 de la longueur de la sortie
  (`detail::end_station_tolerance`, 0,5 µm sur le gabarit centrifuge). Une station
  hors d'ordre est nommée, avec le remède quand c'est la sortie ou l'entrée. Une
  `Station` donnée par une forme (`shape`) est traitée comme une trace.
- Les erreurs d'une trace nomment sa rangée et son bord (« blade row X's trailing
  edge: … »).

### 2.4 Ordre le long du canal

- Les stations dures (entrée, bords dans l'ordre des rangées, sortie) doivent avoir des
  pieds **strictement croissants** sur le moyeu et sur le carter.
- Deux stations dures consécutives ne doivent pas se couper. Le test porte sur leurs
  polylignes (≈ 100 points), et non plus sur z point par point.
- Les rangées restent données dans l'ordre de l'écoulement. tbf les triera par le pied
  de leur BA sur le moyeu, plus par `zStart`.
- Le test « une station sort du canal » devient un test de côté : le point doit être à
  gauche du moyeu et à droite du carter (§ 2.6), au lieu de `r_hub(z) < r < r_shroud(z)`.

### 2.5 Compatibilité

- **Aucune rupture de source.** Tous les champs actuels gardent leur sens.
- **Cas axiaux et mixtes** (carters à z croissant, `inlet_station`/`outlet_station`
  donnés ou non : `Options::station_spacing`, `Auto`) :
  les carters y sont suivis par z **par défaut**, comme avant : la répartition des
  stations en z est gardée pour ne pas déplacer les résultats des consommateurs actuels. Grilles et solutions sont **identiques
  bit à bit** : vérifié sur Rotor 37 (grille et solution), sur un moyeu bossu avec une
  trace couchée et sur les traces hors carters. La répartition en abscisse curviligne
  ne vaut donc que pour les autres canaux, ou sur demande (`StationSpacing::ArcLength`).
  Elle est préférable sur une roue centrifuge dont les carters finissent radiaux à z
  encore croissant : sur le gabarit de tbf non prolongé, avec le modèle de glissement et les options
  par défaut (`MeridionalGradient::Auto`), cos(φ + γ) minimal 0,88 au lieu de 0,70,
  262 itérations au lieu de 458 (255 au lieu de 456 sans les termes du gradient
  méridien). Rotor 37 donné par ses pieds {0, 0} / {1, 1} redonne le même calcul au
  bit près, en 110 itérations (avant ce découplage, et avant la relaxation de
  `fix/relaxation-stations`, Vm bougeait de 2e-5 et il fallait 191 itérations au lieu
  de 189).
  - Cette identité au bit près vaut pour le **méridien** seulement. L'aube-à-aube ne
    l'est plus sur un cas axial : `make_b2b_solver` passe l'épaisseur normale
    (`setThickness(b)`) et PH vient d'atan2 (§ 3). L'écart sur W reste sous 1e-12
    (`test_b2b_thickness.py`).
- **Nouveaux avertissements :** `Result::warnings` (stations obliques, ce que dit le modèle de glissement du plugin ;
  § 1 et § 2.8). Le statut ne change pas.
- **Un cas accepté aujourd'hui peut devenir refusé :** un cas axial dont un bord est
  très couché le long de l'écoulement, sous `Options::min_crossing_cos` (§ 2.7). Le
  refus a lieu dans `make_case` sur la grille initiale, ou en `Status::Diverged`
  pendant les itérations. Rotor 37 et tous les tests existants passent ; le seuil se
  baisse au besoin.
- **Un cas refusé aujourd'hui deviendra accepté :** une trace de bord qui ne croise pas
  le canal en z mais le croise géométriquement (il faut alors une entrée ou une sortie
  par ses pieds, ou des carters non monotones en z).
- Pour tbf, la migration est simple :
  - passer `inlet_station`/`outlet_station` depuis ses `StationFeet` (la
    répartition reste en z sur un canal à z croissant) ;
  - pour un canal qui devient radial (centrifuge), passer
    `Options::station_spacing = StationSpacing::ArcLength` : `Auto` y garde la
    répartition en z tant que z croît, et serre les stations là où les carters
    tournent. Sur le gabarit centrifuge non prolongé, avec le modèle de glissement et les options par
    défaut, cos(φ + γ) minimal 0,88 au lieu de 0,70, et 262 itérations au lieu de
    458 ;
  - trier les rangées par le pied de leur BA ;
  - remplacer le repli `zStart`/`zEnd` par les pieds des bords (`BladeRow::le` /
    `te`, § 2.3). En abscisse curviligne, un bord sans trace ni pieds est la droite
    z = cte : elle est refusée si un carter atteint ce z plus d'une fois, comme le BF
    du centrifuge à z = L, où le moyeu reste à ce z sur toute sa partie radiale ;
  - Le modèle passé à toutes les rangées : `Slip::centrifugal_only` (§ 2.8) ;
  - poids de débit : **réglé**. tbf pondère par q(i, j) − q(i, j−1), la différence du
    débit cumulé de yams, qui porte déjà cos(φ + γ) ;
  - signe des angles métal : **réglé côté tbf** (sa PR 86 adopte la convention de
    yams, § 4).

### 2.6 Écarts à la proposition (implémentation)

- `Station::shape`, quand il est donné, définit la station (coupée ou prolongée aux
  carters, comme une trace) : les pieds ne servent pas.
- Côté d'un carter : en abscisse curviligne, c'est la distance signée au point le plus
  proche de la courbe (projection affinée sur la courbe, pas sur sa polyligne), à la
  tangente au-delà des bouts. En mode z, c'est r − r(z), comme avant. Ce test sert à
  couper les traces, à orienter une trace et à vérifier que les stations restent dans
  le canal.

### 2.7 Conditions géométriques contrôlées dans `make_case` et pendant le calcul

- **L'écoulement traverse les stations : cos(φ + γ) ≥ `Options::min_crossing_cos`
  (0,3 par défaut, soit 72,5° d'obliquité au plus).**
  - Contrôlé en chaque nœud. φ suit les lignes de la grille, γ suit les stations.
  - Sous le seuil, le débit (en cos(φ + γ)) et la relocalisation des lignes de courant
    sont mal conditionnés.
    - Sur la grille initiale, le cas est **refusé** (`invalid_argument`), avec la
      station, la ligne et la valeur.
    - Pendant les itérations, les lignes de courant bougent : le contrôle est refait
      après chaque mise à jour des métriques (`GridInfo::min_crossing_cos`, recopié
      depuis l'option). En dessous, le calcul s'arrête en `SolverDivergence`, donc en
      `Status::Diverged` avec le même message.
    - Hors de l'API, `GridInfo::min_crossing_cos` vaut 0 : seul un écoulement le
      long d'une station ou qui la retraverse à rebours (cos ≤ 0) arrête le calcul.
  - Le coude à 90° du centrifuge le passe (cos(φ + γ) > 0,5 partout), et un test le
    couvre. Un bord très couché le long de l'écoulement est refusé (test, cos = 0,27).
  - Rotor 37 le passe, et sa grille reste identique au bit près. Seul le test de
    découpe d'une trace couchée sur une bosse du moyeu (cos = 0,085, une géométrie de
    test, pas un cas à résoudre) abaisse le seuil à 0,05.
- **φ continu le long des lignes de courant.**
  - `compute_angles` déroule φ (et γ, le long des stations) par multiples de 2π, pour
    qu'il ne saute pas au passage de ±180°.
  - La courbure, dérivée de φ en m (`compute_curvature`), reste donc juste dans un
    canal de retour (z redescendant puis r décroissant) : aucune borne sur φ.
  - Les termes en sin φ, cos γ et cos(φ + γ) ne changent pas (fonctions périodiques).
  - Les canaux axiaux restent identiques : leur φ est dans ]−90°, 90°[ et n'est pas
    déroulé.
  - Le déroulement se fait ligne par ligne, depuis la première station. Deux lignes
    voisines peuvent donc différer de 2π si leurs premiers angles sont de part et
    d'autre de ±180°. C'est sans effet : rien ne dérive φ le long des stations.
  - `streamtube.h` recalcule son propre φ par atan2, sans le dérouler. C'est sans effet
    pour l'aube-à-aube, qui n'en prend que le cosinus et le sinus.
  - Test : demi-tour sur des arcs concentriques. φ va de 90° à 270° sans saut, et la
    courbure vaut 1/R aux parois à 2 % près.

### 2.7 bis Stations dans un coude (`StationSpacing::Normal`)

- **Le défaut d'`ArcLength` dans un coude.** Entre deux stations dures (entrée, bords
  des rangées, sortie), une station intermédiaire a ses pieds à la même fraction de
  l'abscisse curviligne de chaque carter. Dans un coude, les carters n'ont pas la même
  longueur (π r sur le moyeu intérieur, π (r + b) sur le carter extérieur d'un demi-tour
  concentrique) : les pieds se décalent le long du coude, et la station finit presque
  le long de l'écoulement.
  - Constaté sur `ko_impeller_1` de tbf (roue, diffuseur à aubes, crossover à 180°,
    retour radial, sortie axiale) : 31 stations refusées, cos(φ + γ) = 0,18 à la
    station 21, sous le seuil de 0,3 ; le même refus de 15 à 81 stations.
  - Test : un crossover analytique (sortie radiale de r 0,05 à 0,1, demi-tour autour
    du moyeu de rayon 4 mm, largeur 5 mm, retour jusqu'à r 0,09), cos minimal 0,07.
- **`StationSpacing::Normal`.** Les stations restent réparties le long de l'abscisse
  curviligne moyenne, comme avec `ArcLength`, mais leurs pieds sont appariés pour que
  chacune coupe le moyeu et le carter **sous le même angle** : la corde est normale à
  la bissectrice des tangentes des deux carters, soit les rayons d'un coude
  concentrique, et la normale commune de deux parois parallèles.
  - `detail::FootPairing` calcule cet appariement sur les échantillons des carters.
    Depuis chaque point de l'un, il cherche le pied sur l'autre où la projection de la
    corde sur la somme des tangentes change de signe. Il retient les carters allant
    dans le même sens (tangentes à moins de 70°) et la corde la plus courte. Les paires
    sont triées par abscisse moyenne m, et seules celles qui avancent sur les deux
    carters sont gardées. L'écart d = c_shroud − c_hub est tenu en fonction de m.
  - Chaque carter avance d'au moins un quart de l'avance moyenne
    (`FootPairing::min_advance`). Sans cela, à un angle vif d'un carter, les stations
    partiraient en éventail de l'angle, leurs pieds réunis en un point.
  - **Les stations dures ne bougent pas.** Dans chaque bloc, l'écart de chaque station
    dure à l'appariement est corrigé, et la correction s'éteint linéairement sur trois
    cordes de la station (`normal_fade_widths`). Un bord penché garde donc sa
    pente, les stations voisines la partagent, et l'appariement reprend au-delà.
  - Des pieds qui reculeraient sur un carter sont refusés, avec les deux stations dures
    du bloc nommées.
- **Résultats.**
  - Crossover du test, 31 stations : cos minimal 0,997 au lieu de 0,07, convergé en
    12 itérations.
  - 18 variantes (largeur 5 à 12 mm, rayon intérieur 2 à 6 mm, retour jusqu'à r 0,06
    ou 0,09), à 11, 31 et 61 stations : toutes convergent.
    - À 31 et 61 stations, cos minimal ≥ 0,97.
    - À 11 stations, il descend à 0,70 au moyeu dans le coude le plus serré (largeur
      5 mm, rayon 2 mm) : 11 stations ne suivent pas le coude, et φ des lignes de la
      grille, tiré de si peu de points, s'écarte de la paroi.
    - Avec `ArcLength` à 31 stations, cos minimal de 0,01 à 0,52. Les retours courts
      sont refusés, ou leur grille n'est même pas construite.
  - Avec un diffuseur à aubes dans la sortie radiale, les bords sont les mêmes qu'avec
    `ArcLength`, au bit près. Au-delà de 6 stations du BF, cos ≥ 0,99 jusqu'à la
    sortie. Le BF lui-même penche (cos 0,85, ses pieds au même paramètre sur des
    carters de longueurs différentes) : c'est la station donnée.
  - `ko_impeller_1` avec `Normal` (essai local, tbf modifié pour le passer) : plus
    aucun refus, de 11 à 81 stations, et cos(φ + γ) ≥ 0,83.
    - Le calcul s'arrête en `FlowReversal` (en `NotConverged` à 15 et 41 stations).
    - Vm est au plancher en deux endroits : au moyeu de la roue juste après son BA, et
      le long du carter extérieur, du sommet du coude jusqu'à la sortie.
    - C'est l'écoulement que le modèle donne à ce point de fonctionnement (courbure
      forte du coude, fluide parfait), pas la place des stations.
- **Limite : angle vif ou coude serré.**
  - Sur un angle vif d'un carter, ou un coude dont le rayon intérieur est petit devant
    la largeur (coude axial-radial sans congé), les tangentes des deux carters ne se
    font plus face à moins de 70°. `FootPairing` n'y trouve aucune paire : l'écart d
    y est interpolé d'une jambe à l'autre, et `min_advance` range les stations en
    éventail depuis l'angle intérieur. Le flux près du carter les traverse alors de
    biais.
  - `Normal` y fait **pire** qu'`ArcLength`, et plus de stations font en général
    plus mal. Coude vif à 90° (axial puis radial, carters de degré 1, largeur 50 mm) :
    `ArcLength` 0,71 à 11 stations, 0,66 à 31, 0,65 à 61 ; `Normal` 0,85 à 11, 0,49 à
    21, 0,30 à 31 (refusé de 10⁻³ sous le seuil), 0,38 à 41, refusé à 61 (0,25). La
    dégradation n'est donc pas strictement monotone : elle dépend de la place des
    stations dans l'éventail.
  - Avec un congé, l'écart se réduit puis s'inverse : `Normal` reste
    derrière avec un congé de 2 mm (0,46 contre 0,76), et passe devant dès 10 mm
    (0,78 contre 0,76 ; 0,86 contre 0,83 à 30 mm).
  - `FootPairing` note ces éventails : les tronçons de m sans paire sur plus de 1 % de
    la longueur moyenne, ou tenus par `min_advance`. Le refus d'une station
    intermédiaire dans un éventail, ou à moins de sa longueur, le dit : angle vif ou
    coude serré, plus de stations n'aident pas, arrondir la paroi ou prendre
    `ArcLength`. Il le dit aussi pour une station qui sort du canal (crossover de
    30 mm autour d'un moyeu de 0,5 mm).
- **Défaut inchangé.** `Auto` garde z, sinon `ArcLength`.
  - Tous les tests passent avec `Normal` forcé partout, sauf la géométrie de refus à
    angles vifs (carters de degré 1 repliés au-delà du radial), où une station touche
    l'angle (cos 0,07).
  - Passer `Auto` à `Normal` sur les canaux radiaux changerait les grilles de tous les
    consommateurs.
  - tbf passe `ArcLength` explicitement sur un canal radial : c'est à lui de passer
    `Normal`. Pour un crossover ou un retour à 180°, `Normal`. Ailleurs, essayer
    `Normal`, puis `ArcLength` si `make_case` refuse : un coude vif sans congé peut
    être mieux traité par `ArcLength`.
- **Message de refus.** Il nomme la station : une station dure (« the trailing edge of
  blade row S1 », « the inlet station »), ou les deux stations dures qui encadrent une
  station intermédiaire. Il situe le point en (z, r) et donne le remède selon le cas :
  - un bord couché le long de l'écoulement ;
  - les pieds d'`ArcLength` décalés dans un coude : prendre `StationSpacing::Normal` ;
  - sous `Normal`, une station dans un éventail (angle vif, coude serré) : arrondir la
    paroi ou prendre `ArcLength` ;
  - une station intermédiaire penchée comme ses voisines dures.
  - Le refus d'une station qui sort du canal suit la même logique. Avant, il parlait
    toujours d'un bord trop penché, même sans rangée.

### 2.8 Glissement, incidence et déviation : des modèles en plugin

**Décision de Sébastien (2026-12-16) : yams ne porte plus de modèle d'aube.**
Les modèles de glissement, la façon dont le glissement s'installe le long de
la rangée, le mélange d'incidence après le bord d'attaque et la corrélation de
déviation sont optionnels et viennent d'un plugin privé, une bibliothèque
partagée chargée à l'exécution. Leur note de conception est partie avec eux.

**Ce qui reste dans yams** :

- le mécanisme du glissement en mode DIRECT : Vu2 = σ U2 + Vm2 tan(κ2), avec
  σ donné (`Slip::factor`, `BladeInfo::slip`) ou fourni par un modèle, l'angle
  de glissement réparti le long de la rangée (`slip_weight`), le Vm2 tenu sur
  l'itération (`SolverCase::slip_vm`) ;
- la répartition linéaire depuis le bord d'attaque (`"linear"`) ;
- la déviation donnée (`BladeInfo::dev`) et son signe (`deviation_sign`) ;
- l'aube équivalente des splitters (§ 6) : le nombre d'aubes transmis aux
  modèles (`effective_blade_count`) ;
- l'inversion conception → direct (`design_to_direct`, `switch_to_direct`),
  quel que soit le modèle ;
- la limite r1/r2 = 0,9 d'une rangée « nettement centrifuge »
  (`centrifugal_ratio_limit`, `Slip::centrifugal_only`).

**L'interface (`blademodels.h`)** est en C : des fonctions de `double`, aucun
type C++ ne traverse la frontière de la bibliothèque. Un plugin exporte
`yams_blade_models_plugin()`, qui rend une table (`yams_blade_models`,
version `YAMS_BLADE_MODELS_ABI`) de quatre sortes de modèles nommés :

| Sorte | Fonction | Donnée |
|---|---|---|
| glissement | `sigma(const yams_slip_input *)` | envergure, φ2, κ2 et sa pente, pente de la ligne de courant, rayons, nombres d'aubes, sens de rotation, épaisseur au bord de fuite |
| répartition du glissement | `weight(m, r, n, i, pitch)` | la ligne de courant dans la rangée, le pas angulaire au bord de fuite |
| mélange d'incidence | `weight(m, r, n, i, pitch)` | idem, le pas au bord d'attaque |
| déviation | `deviation(const yams_deviation_input *)` | la section de grille, angles en degrés |

Un modèle de glissement déclare par ses drapeaux ce que `make_case` doit
contrôler : `YAMS_SLIP_CENTRIFUGAL` (rangées r1 < r2 seulement),
`YAMS_SLIP_ROTOR` (refusé sans rotation), `YAMS_SLIP_FLOW` (σ suit
l'écoulement, évalué à chaque itération par ligne de courant),
`YAMS_SLIP_TURNING` (σ prend la pente de l'angle métal : sur une rangée
dessinée, répartition linéaire seulement). Un σ hors de [0, 1] ou non fini
signale une rangée hors du domaine du modèle.

**Les avertissements d'un modèle viennent du plugin** (interface version 2) :
un modèle de glissement ou de déviation peut porter une fonction
`warning(entrée, texte, taille)` qui écrit une phrase quand il a quelque chose
à dire de son entrée (hors de la plage où il a été calé, correction appliquée,
borne atteinte), et rend 0 sinon. yams n'en connaît pas le contenu. `solve`
l'interroge une fois le calcul fait, sur chaque ligne de courant, avec
l'écoulement résolu au bord de fuite, et en fait un avertissement par rangée
dans `Result::warnings` : « blade row R, slip model 'M': » suivi de la
phrase quand elle est la même sur toutes les lignes de courant, sinon « …, k
of n stream line(s), stream line j: » suivi de celle de la première ligne de
courant qui en a une. Pour une rangée dessinée, c'est `design_to_direct` qui
l'interroge, avec l'angle métal trouvé. L'ancien avertissement de yams sur un
modèle de roues centrifuges au-delà de r1/r2 = 0,9 a disparu : c'est au
modèle de le dire. Les avertissements d'un modèle de déviation sont
accessibles par le registre (`blade_models::deviation(nom).warn(entrée)`) mais
ne sont relayés par aucun calcul : la déviation ne passe pas par
`yams::api`.

**Les pertes d'une rangée viennent du plugin** (interface version 3) : une
cinquième sorte de modèle, `yams_loss_model`, rend le coefficient de perte
d'une rangée sur une ligne de courant. yams lui donne (`yams_loss_input`) la
ligne de courant à travers la rangée (abscisses, rayons, vitesses, angles
métal, largeurs du canal, états statiques, du bord d'attaque au bord de
fuite), le bord d'attaque aux parois, le gaz, le débit, et ce qu'il sait des
aubes (nombres, épaisseurs, jeu, rugosité, col ; 0 quand ce n'est pas connu).
Le col est donné à yams par sa largeur en fonction de l'envergure
(`Loss::throat_width`, la plus petite distance entre deux aubes voisines sur
la surface de courant) et sa place le long de la rangée
(`Loss::throat_position`, au bord d'attaque par défaut) ; un modèle reçoit la
largeur sur sa ligne de courant, son abscisse méridienne, et l'aire des cols
de la rangée, que yams intègre à travers les lignes de courant.
Une rangée en mode conception n'a pas encore d'angle métal : le modèle reçoit
ceux que la conception lui donnerait pour l'écoulement de l'itération (l'angle
de l'écoulement relatif, moins les parts du glissement et de la déviation,
comme `switch_to_direct`) : au bord d'attaque l'angle est celui de
l'écoulement (incidence nulle), et le coefficient est celui de l'aube que la
conception rend. La rugosité donnée est une Ra. Un calcul n'est dit convergé que
si les coefficients des modèles ont cessé de bouger (`SolverCase::loss_tolerance`),
et le résultat avertit quand un coefficient dépasse ce que le solveur retire
(95 % de la pression totale relative).
Le coefficient est défini par l'interface, sans formule de modèle : la perte
de pression totale relative, prise à l'état du bord d'attaque, rapportée à la
pression totale relative moins la pression statique au bord d'attaque ; la
pression totale d'un point de la rangée est celle sans perte multipliée par
1 − ω̄ (pt1,rel − p1) / pt1,rel, part linéaire en m (la même entropie quel que
soit le rayon du bord de fuite). Drapeaux : `YAMS_LOSS_ROTOR`,
`YAMS_LOSS_CENTRIFUGAL` (refusés ailleurs par `make_case`),
`YAMS_LOSS_MEAN_LINE` (modèle de ligne moyenne : interrogé sur la ligne de
courant du milieu, son coefficient pris sur toutes). Côté `yams::api`,
`BladeRow::loss` (`Loss`) porte soit le coefficient donné contre l'envergure,
soit le nom du modèle et les données d'aube. Le solveur interroge le modèle au
début de chaque itération à partir de la troisième (`SolverCase::loss_start`),
sur l'écoulement de la précédente, et avance de
moitié vers sa réponse (`SolverCase::loss_relaxation`), sans que le coefficient
bouge en une itération de plus d'un dixième de la pression totale relative du
bord d'attaque (`SolverCase::loss_step` : interrogé sur l'écoulement des
premières itérations, loin de la solution, un modèle peut répondre un
coefficient au-delà de toute pression) ; une réponse non finie
laisse le coefficient où il est, et `solve` le dit dans `Result::warnings`.
`Result::loss_coefficients` donne les coefficients pris, par rangée et par
ligne de courant. L'ancien `BladeInfo::omg_` (perte retirée de la pression
totale absolue, rapportée à ρW²/2) reste tel quel pour qui construit son
`SolverCase` à la main.

**Tronçon sans aubes** (`BladeRow::vaneless`, `MeridionalBladeMode::VANELESS`) :
une « rangée » entre deux stations où l'écoulement n'est pas guidé (diffuseur
lisse, espace entre une roue et des aubes, coude). Pas d'angle métal, pas de
nombre d'aubes, pas de glissement, pas de conception, pas de rotation
(`make_case` refuse les trois derniers). Le moment cinétique y est conservé le
long des lignes de courant, moins ce que les parois en prennent : `Loss::swirl`
(r Vu à la sortie sur r Vu à l'entrée, contre l'envergure, avec
`Loss::coefficient`), ou un modèle du plugin. Ce modèle n'est pas un modèle de
perte de rangée : il rend deux nombres, le coefficient de perte (même
définition, sur l'entrée du tronçon) et le moment cinétique laissé
(`yams_vaneless_model`, `yams_vaneless_output`). Il reçoit la ligne de courant
comme un modèle de perte (`yams_loss_input`), sans aubes : comptes, épaisseurs
et col à 0, `k` l'angle de l'écoulement, avec la rugosité et la viscosité de
`Loss`. Ces modèles sont dans une table à part
(`yams_vaneless_models`), qu'un plugin exporte par une seconde fonction,
`yams_vaneless_models_plugin` : la table `yams_blade_models` et sa version ne
changent pas, un plugin sans cette fonction n'a pas de tel modèle, et un yams
antérieur ne la cherche pas. Un programme enregistre les siens par
`register_vaneless_models`. Le solveur tient les deux nombres comme le
coefficient d'une rangée (`SolverCase::loss_held`, `swirl_held`, mêmes
relaxation, départ et tolérance), et répartit ce qui est pris linéairement en m
le long du tronçon. `Result::swirl_left` donne le moment cinétique laissé, par
rangée et par ligne de courant. Sans `loss`, le tronçon est comme s'il n'y
avait pas de rangée. L'équilibre le long d'une station oblique
(`eq_vu_vaneless`, avec les termes du gradient méridien) prend la force
méridienne des parois du bilan de puissance et de moment : entropie et moment
cinétique y sont fixés séparément, la force n'a pas à être opposée à la
vitesse. `Loss::swirl` se donne avec `Loss::coefficient` (0 pour un tronçon
qui ne prend que du moment cinétique). Limite : le tronçon ne peut pas partir du bord de fuite
d'une rangée (il lui faut une station en amont qui ne soit pas dans une
rangée).

**Chargement** : `yams::blade_models::load(chemin)`, ou la variable
d'environnement `YAMS_BLADE_MODELS` lue au premier accès ; un programme peut
aussi enregistrer ses propres tables (`register_models`). Chaque programme
qui inclut yams a son registre (yams est en en-têtes) : Turbo Blade Forge et
le module Python chargent chacun le plugin. La bibliothèque n'est jamais
déchargée.

**Choix par nom** :

- `Slip::model` : nom d'un modèle de glissement ; vide, celui par défaut du
  plugin. Sans plugin, une rangée avec `Slip` sans `factor` est refusée par
  `make_case`, le message disant de charger un plugin ou de donner σ.
- `Slip::distribution` : `"linear"` ou un nom du plugin ; vide, celle par
  défaut du plugin, ou `"linear"` sans plugin. **Conséquence : un même
  problème avec `Slip::factor` et la répartition par défaut ne donne pas la
  même charge dans la rangée avec et sans plugin** (la sortie est la même).
  Donner `"linear"` pour un résultat indépendant du plugin.
- `Options::incidence_blending` : vide (pas de mélange), un nom, ou
  `"default"`.
- `BladeInfo::compute_dev` : le modèle `BladeInfo::deviation_model`, ou celui
  par défaut du plugin ; sans plugin, erreur.
- `Loss::model` d'une rangée `vaneless` : nom d'un modèle de tronçon sans
  aubes (`yams::blade_models::vaneless_names`) ; vide, celui par défaut du
  plugin.
- Python : `yams.load_blade_models`, `yams.blade_models()`,
  `yams.slip_factor`, `BladeInfo.set_slip_model`, `set_slip_distribution`,
  `set_incidence_blending`, `set_deviation_model`.

**Tests** : `tests_blademodels` éprouve le registre et les accroches du
solveur (glissement, répartition, mélange d'incidence, déviation, aller-retour
conception → direct, pertes, tronçon sans aubes) avec des modèles factices. Les tests de yams tournent
sans plugin (ctest vide `YAMS_BLADE_MODELS`). Les valeurs des vrais modèles
et leurs calculs complets sont testés dans le dépôt du plugin, qui compile
les en-têtes de yams : **à relancer quand yams change**.

**Limites** :

- pas de déchargement ni de version par modèle : seule la version de
  l'interface est contrôlée, et un plugin d'une autre version est refusé (un
  plugin de la version 1 doit être recompilé) ;
- le plugin et le programme doivent partager l'ABI C de la plateforme, rien
  de plus (pas la même bibliothèque standard C++) ;
- l'historique git de yams garde les modèles tels qu'ils y étaient (accepté) ;
- Turbo Blade Forge utilise `Slip{.centrifugal_only = true}` : il lui faut
  charger le plugin, sinon `make_case` refuse ses roues centrifuges.

## 3. Aube-à-aube (`streamtube.h`, `BladeToBladeCurvatureSolver`)

- `PH = atan2(dR/dM, dZ/dM)` au lieu de `atan(dR/dZ)`. C'est valable en radial et
  quand z décroît.
- **Épaisseur de la nappe.** On passe l'épaisseur b normale à la ligne de courant
  (`setThickness(b)`). Le débit devient `ρ W cos β · b · r`, au lieu de `cos φ · τ`
  avec τ = b / cos φ.
  - `setDr` reste comme alias (b = τ |cos φ|) pour les appelants actuels.
  - `make_b2b_case` ne refuse plus les lignes quasi radiales.
- **Autres usages de `CP`, `SP` et `G4` (vérifiés).**
  - `G4` (dr/dm désormais) ne sert qu'à φ.
  - `SP` entre dans le terme de Coriolis 2ω r sin φ cos β de l'équation des gradients
    d'entrée et de sortie (`bladeToBladeCurvatureSolver.h`, calcul de `Q_`) : il est
    juste en radial (sin φ = 1) dès que φ vient d'atan2.
  - `CP` ne sert plus que dans le débit sous `setDr`.

## 4. Validation

1. **Diffuseur lisse radial pur.**
   - Géométrie : moyeu en z = 0, carter en z = b, de r1 à r2, entrée et sortie radiales.
   - En incompressible, la solution est analytique : Vm = ṁ / (2π r b ρ) et r·Vu
     constant.
   - En compressible, on vérifie la conservation de Tt, de Pt (sans perte) et de r·Vu.
2. **Canal axial → radial sans aube** (coude à 90°) : on vérifie que le calcul converge,
   que le débit est conservé et que la vitesse se répartit comme attendu (survitesse au
   carter dans le coude).
3. **Roue centrifuge, puis diffuseur lisse jusqu'à R3 = 1,5·R2.**
   - Le cas test est le gabarit de tbf : carters et traces reconstitués depuis tbf, comme
     `tests/propeller_case.h`, prolongés radialement de 0,5·R2.
   - Sans glissement, on vérifie la convergence, le débit et r·Vu conservé dans le
     diffuseur. Le travail d'Euler y est cohérent avec l'angle métal *par construction* :
     ce n'est pas un critère.
   - Avec glissement, on vérifie (tests `slip`, `slip_compressible_design_point`,
     `slip_domain`) :
     - au BF, Vu₂ = σU₂ + Vm₂ tan κ₂ sur chaque ligne de courant, pour un facteur
       donné variable en hauteur et pour le modèle (à 1e-4) ;
     - le travail d'Euler ΔH = ω(r₂Vu₂ − r₁Vu₁) ligne par ligne, la rothalpie
       conservée ;
     - les inégalités strictes, ligne par ligne : travail(Z = 12) < travail(Z = 12 +
       12 splitters) < travail(sans glissement). C'est l'effet du splitter ;
     - le refus du modèle sur une rangée axiale, et σ dans [0, 1] sur tout le domaine.
4. **Aube-à-aube** sur une ligne de courant de ce cas, dans la partie radiale de la roue :
   la condition de Kutta, le débit, et des angles cohérents avec le calcul méridien.
5. **Non-régression :** tous les tests actuels (axiaux, Rotor 37) inchangés.

**Point à signaler à tbf : la convention de signe des angles.**

- Le gabarit hélice et le gabarit centrifuge passent des angles métal *positifs* avec
  un rpm positif. En convention yams, β = atan2(Wu, Vm) avec Wu = Vu − ωr, donc
  l'écoulement relatif d'entrée sans pré-rotation est à β < 0.
- Sur l'hélice, cela demande au rotor de tourner l'écoulement de −79° à +83° : c'est
  la divergence analysée en branche A.
- Avec rpm = −3000, le même cas n'a plus aucun point en inversion d'écoulement.
- Les cas test de yams utilisent la convention yams (angles de signe opposé à ceux
  de l'ancien gabarit de tbf). **Réglé côté tbf : sa PR 86 adopte la convention de
  yams.** Le cas hélice de signe opposé reste un cas de robustesse.

## 5. Plan des étapes (un commit cohérent chacune)

1. Cette note.
2. `Wall` par paramètre et abscisse curviligne, polygone du canal, `Station` et pieds,
   entrée et sortie par défaut, ordre et répartition le long du canal. Tests : un cas
   axial donné par des pieds = le même cas donné en z ; un canal mixte ; refus des
   ordres invalides.
3. Traces de bord par intersection avec les carters. Tests : BF radial du centrifuge,
   trace inclinée, z redescendant.
4. Validation du solveur : diffuseur lisse analytique, coude, roue centrifuge et
   diffuseur. Si le cœur doit être corrigé, la correction est commitée à part, avec
   son test.
5. Aube-à-aube radial : `PH`, épaisseur normale, `make_b2b_case`. Test sur le cas
   centrifuge.
6. Révision après relecture : champs nouveaux en fin de struct, refus d'une station par
   défaut qui sort du canal, contrôle de cos(φ + γ), φ déroulé. Tests : coude, bord
   couché refusé, canal de retour (courbure d'arcs concentriques sur un demi-tour).
7. Glissement (`Slip`, modèle, `splitter_count`). Tests : facteur donné, modèle sur
   le centrifuge, effet du splitter.

L'API Python (`pyams`) n'expose pas `meridionalapi.h`. Elle gagne seulement
`BladeToBladeCurvatureSolver.setThickness` (étape 5).

## 5 bis. Résultats

Chaque étape est un commit de `feat/radial-channel`.

- **Diffuseur lisse radial :** Vm·r constant à 1e-9 en incompressible ; en
  compressible, ρ·Vm·r constant à 1e-3, r·Vu, Tt et Pt conservés. Le cœur méridien
  n'a demandé aucune retouche.
- **Canal centrifuge sans aube :** dans le coude, la vitesse au carter dépasse 1,4 fois
  celle du moyeu (le centre de courbure est du côté du carter) ; elle est uniforme dans
  le diffuseur. Tt, Pt et r·Vu sont conservés.
- **Roue centrifuge et diffuseur :**
  - à 80 000 tr/min en incompressible et à 40 000 tr/min en compressible, le calcul
    converge : sortie à l'angle métal, travail d'Euler, rothalpie conservée, r·Vu
    conservé dans le diffuseur ;
  - **au point nominal en compressible** (80 000 tr/min, 85 m/s), le calcul converge
    mais finit en `FlowReversal` : des points de plancher au moyeu, au milieu du coude,
    où Vm descend vers 23 m/s ;
  - leur nombre baisse quand on raffine les lignes de courant (11 → 7 → 3 avec 11, 21
    et 41 lignes). C'est la tendance au décollement du côté moyeu sous forte charge, un
    point de conception de la roue et pas une limite de l'API.
- **Aube-à-aube** sur la ligne médiane, de l'entrée axiale au diffuseur radial (φ
  jusqu'à 89,8°) : il converge en gardant le débit, et la condition de Kutta se ferme à
  1,7° au-delà de l'angle métal.
- **Contrôles (étape 6) :** le coude du centrifuge passe cos(φ + γ) > 0,5 ; le bord
  couché (cos = 0,27) est refusé. Dans le canal de retour (demi-tour sur des arcs
  concentriques de rayons 0,2 et 0,4), φ va de 90° à 270° sans saut. La courbure vaut
  1/R aux parois à 2 % près.
  - Bogue trouvé et corrigé : deux stations sur une même droite sans se recouvrir
    (l'entrée et la sortie du demi-tour) étaient vues comme croisées.
- **Glissement (étape 7)**, roue à 80 000 tr/min en incompressible, 85 m/s :

  | Cas | σ (moyeu, milieu, carter) | Travail (J/kg) |
  |---|---|---|
  | sans glissement | 1 | 136 600 |
  | Modèle de glissement, Z = 12 | 0,837 | 107 700 (−21 %) |
  | Modèle de glissement, Z = 12 + 12 splitters | 0,899 | 118 900 (−13 %) |
  | Modèle de glissement, Z = 12 + 12 splitters de demi-longueur (Z = 18) | 0,877 | 115 100 au milieu (−16 %) |

  - Avec un r₁/r₂ unique (0,50, sous ε = 0,56), la correction ne s'applique pas sur
    cette roue : σ est uniforme en hauteur.
  - Au point nominal en compressible, le calcul avec le modèle de glissement converge, sans point au
    plancher (il finit en `FlowReversal` sans glissement).
  - Vu₂ = σU₂ + Vm₂ tan κ₂ est vérifié à 1e-4, et le calcul converge dans les trois
    cas : en ~270 itérations avant la relaxation de #30, en 151 à 153 aujourd'hui avec
    les options par défaut (149 à 151 sans les termes du gradient méridien). Au point
    nominal en compressible avec le modèle de glissement : 137 itérations.
- **3e vérification :**
  - Stations obliques en radial : erreur bornée et documentée (§ 1), avertissement
    sous cos(φ + γ) = 0,9.
  - `Wall::c_of_z` sur un carter exactement à z constant (degré 1) rendait le point
    de fin. Un échantillon à z₀ compte désormais comme contact, et deux contacts ou
    plus sont refusés (test).
  - Indépendance au raffinement, canal centrifuge sans aube, à 31, 61 et 121
    stations. À l'entrée, qui voit la courbure du coude, l'écart est de 0,29 % puis de
    0,14 % (ordre 1). À la sortie, dans le diffuseur, il est de 3e-5 sur toutes les
    grilles.
- **Bogue antérieur corrigé :** `BladeToBladeCurvatureSolver` n'initialisait pas `omg`
  ni `Mf`. Sans `setRotationSpeed`, la convergence changeait d'un calcul à l'autre.

## 6. Splitter : aube équivalente (décidé)

**Décision de Sébastien (2026-12-11) : l'aube équivalente (option A).**

- Dans cette branche, le splitter entre par `BladeRow::splitter_count` dans le nombre
  d'aubes du modèle de glissement (§ 2.8).
- Le BA du splitter comme station dure dans la rangée, son angle métal propre et le
  blocage viendront avec les épaisseurs, plus tard.
- La comparaison qui a fondé la décision est gardée ci-dessous.

**Ce que le modèle actuel voit d'une aube :**

- en mode DIRECT, l'angle métal impose β, l'angle relatif de l'écoulement sur toute la
  hauteur ;
- le nombre d'aubes `z_` n'intervient que dans le blocage (`BladeInfo::tb`, épaisseur
  tangentielle z·t / (r cos k)) et dans les corrélations de déviation (solidité c/s) ;
- **aujourd'hui, l'API ne passe ni épaisseur ni déviation.** Un splitter dont la
  cambrure suit celle de l'aube principale n'y changerait donc *rien*.

| | A. Aube équivalente | B. Deux aubes dans le même canal, un seul rpm |
|---|---|---|
| Principe | une rangée ; de la trace du BA du splitter au BF, Z passe à Z + Z_s (blocage, solidité) ; l'angle métal est celui de l'aube principale, ou la moyenne pondérée par le pas si le splitter diffère | deux `BladeInfo` qui se chevauchent en m sur les mêmes points de grille |
| Solveur | `z_` devient une fonction z(m, l), le blocage la somme des épaisseurs ; le BA du splitter est une station dure *à l'intérieur* de la rangée (i1 < i_s < i2) ; peu de code | un point de grille n'a qu'un `iB`, un `k` et un Vu : une solution axisymétrique ne porte qu'un angle par point, il faut de toute façon moyenner les deux angles, ce qui revient à A ; refonte de `iB`, des contrôles d'ordre et de `apply_blade_info` |
| Blocage | exact (somme des épaisseurs) | idem, après fusion |
| Déviation / glissement | facteur de glissement (modèle du plugin) à Z effectif : Z + Z_s·(longueur du splitter / longueur de l'aube) ou Z + Z_s, au choix de la corrélation ; un seul point d'application | deux déviations qu'il faudrait combiner : pas de sens en axisymétrique |
| API | `BladeRow::splitters` : {`le_trace`, `blade_count`, `metal_angle` optionnel, épaisseur}, BF commun ou propre | deux `BladeRow` de même rpm autorisées à se chevaucher, plus une règle de fusion |
| Aube-à-aube | il faut un passage à deux aubes (pas 2π/Z, aube principale + splitter) : c'est un travail propre à l'aube-à-aube, et il est le même dans les deux options | idem |

**Recommandation : A (retenue).**

- En méridien, B se ramène à A : un seul angle par point.
- B coûte une refonte du modèle de données pour un résultat identique.
- A ne prend son sens qu'avec le blocage (épaisseurs) ou un modèle de glissement en
  sortie de roue. Il faudrait donc les ajouter à l'API en même temps.

**Côté tbf :**
- passer le nombre de splitters dans `splitter_count` et activer `slip` sur la roue ;
- ne pas passer le splitter comme une rangée à part.

## 7. Plancher de Vm en aval d'une roue : un écart de travail porté sans mélange

**Le cas : `ko_impeller_1` de Turbo Blade Forge (tbf f2d53d1, yams 8052ff7).**

- Le canal : entrée axiale, roue (80 000 tr/min, 5 aubes, β2 = −30°, modèle de glissement), diffuseur
  radial aubé, coude à 180°, retour radial vers l'intérieur sans aube, sortie axiale.
- Le calcul finit en `FlowReversal` à tous les débits essayés, de 30 à 140 m/s d'entrée.
- Les points au plancher sont le long du shroud, dans le coude (stations 18 à 22, sur
  31) et en sortie axiale (29 à 31). À 30 et 60 m/s, d'autres sont au moyeu, à
  l'entrée de la roue.

**Ce n'est pas un artefact du solveur.**

- Le plancher reste aux mêmes points quand on serre la tolérance : 1e-4, 1e-5, 1e-6
  (13, 35 et 54 itérations). Ce n'est donc pas une détection trop précoce.
- Il reste aussi à 21, 61 et 91 stations, en `ArcLength` (seule 11 stations passe),
  en `DoubleDifferentiation` comme en `ThreePoint`, et à 21 lignes de courant.
- Le gradient méridien l'aggrave (`On` : 47 points au lieu de 23 à 30 m/s). Le
  glissement du modèle le réduit (sans lui, 53 points).
- Les rayons de courbure estimés dans le coude sont réguliers : 8 à 14 mm au moyeu, 14
  à 17 mm au shroud, pour une largeur de 5 à 8 mm.

**C'est l'équilibre radial lui-même qui impose Vm² < 0.**

Le bilan de Vm²/2 du moyeu au shroud, à 100 m/s, terme par terme le long des stations :

| station | Δ(Vm²/2) | courbure | dH (travail) | swirl d(rVu) |
|---|---|---|---|---|
| 14, sortie du diffuseur | −1789 | 0 | −1704 | −111 |
| 19, sommet du coude | −2613 | −931 | −2047 | −58 |
| 31, sortie | −1681 | +417 | −1828 | −293 |

- Le terme dominant est le gradient d'enthalpie totale en travers des lignes de courant.
- Au bord de fuite, la roue donne au moyeu 1768 J/kg de plus qu'au shroud. C'est 2 % de
  son travail, venu d'un écart de Vm de 2 % et de rayon de 0,4 % entre moyeu et shroud :
  Vu2 = σ U2 + Vm2 tan β2.
- Le solveur porte cet écart sans mélange jusqu'à la sortie. Partout où l'énergie
  cinétique méridienne moyenne tombe sous lui, le tube de courant le plus pauvre
  (le shroud) n'a plus de Vm. C'est le cas dans le coude (Vm²/2 de 1190 à 1530 J/kg) et
  en sortie (870 à 1010 J/kg).
- Le swirl n'y est pour rien. Avec les aubes du diffuseur ramenées à 0° en sortie (plus
  de Vu dans le retour), les mêmes points restent au plancher.
- La courbure du coude ajoute environ un tiers dans le coude, et aide en sortie.
- La preuve par l'écart de travail : on tord l'angle de bord de fuite de la roue de
  d (l − 1/2) degrés, l de 0 au moyeu à 1 au shroud. À 100 m/s :

  | d | H moyeu − H shroud (J/kg) | points au plancher |
  |---|---|---|
  | 0 | 1768 | 8 |
  | +1 | 1273 | 5 |
  | +2 | 778 | 3 |
  | +3 | 284 | 3 |
  | +4 (−32° au moyeu, −28° au shroud) | −212 | 0, `Converged` en 13 itérations |

**La géométrie du retour diffuse beaucoup.** La section 2πrb :

| endroit | section (cm²) |
|---|---|
| entrée | 29,7 |
| sortie de la roue | 13,5 |
| sortie du diffuseur | 20,6 |
| sommet du coude | 55,7 |
| fin du retour | 27,3 |
| sortie | 40,7 |

- La largeur méridienne passe de 4,0 mm à 7,9 mm dans le coude.
- Le Vm moyen tombe de 75 à 45 m/s du diffuseur au coude, à 100 m/s d'entrée.

**Le point de fonctionnement.**

- 100 m/s est le point d'adaptation de l'inducteur.
  - Au pied (r = 0,012, U = 100 m/s), l'angle métal −45° demande Vm ≈ 100 m/s.
  - En tête (r = 0,033, U = 276 m/s), −72,9° demande 85 m/s.
  - À 30 m/s, l'incidence au pied est de +28°. Les points au moyeu à l'entrée de la
    roue sont cette incidence, imposée sans modèle d'incidence : une recirculation au
    pied de l'inducteur, attendue à ce débit.
- La roue bloque entre 110 et 115 m/s (0,38 à 0,39 kg/s).
  - Elle bloque près de sa sortie (station 8, section 15,4 cm²).
  - L'écart de débit passe de 6e-3 à 0,30.
- Entre l'adaptation et le blocage, le plancher du coude ne disparaît jamais :
  8 points à 100 et 110 m/s, 5 points jusqu'à 140 m/s.

**Ce qui en découle dans yams.**

- Avec des points soniques, `Status::Choked` passe avant `FlowReversal`.
  - De 115 à 140 m/s, la roue bloque : il manque 30 à 38 % du débit, avec 6 à 24
    points soniques.
  - Pourtant le statut disait `FlowReversal`, dont le remède (plus de débit) le
    bloquerait davantage.
  - `Result::floor_points` compte toujours les points au plancher.
  - Un écart de débit seul, sans point sonique, reste après `FlowReversal`. À une
    tolérance lâche, les débits des stations peuvent ne pas être établis : à
    105 m/s, l'écart vaut 2e-3 à `tol_rel_pos` 1e-4, mais 1e-4 à 1e-6, sans blocage.
  - À 110 et 112 m/s, la tolérance de tbf (1e-4) arrête le calcul à 12 itérations,
    avant que le blocage n'apparaisse. À 1e-5, il apparaît : 6 points soniques et un
    écart de débit de 0,31.
- Un avertissement situe les points au plancher, quel que soit le statut.
  - Il les donne par suites de stations dans un même endroit : dans une rangée, ou
    entre deux stations dures.
  - Pour chaque suite, il donne les lignes de courant, les (z, r) des premier et
    dernier points, et le Vm²/2 moyen en travers de sa première station.
  - Hors des rangées, il donne aussi l'écart de l'enthalpie totale effective
    H − ∫ (Vu/r) d(rVu), intégrée du moyeu au shroud. Sans courbure ni pertes,
    d(Vm²/2) = dH − (Vu/r) d(rVu) en travers de la station : comparer dH seul à
    Vm²/2 ne vaut que sans swirl.
    - En aval d'une roue sans diffuseur, le terme de swirl compense presque tout
      l'écart. Sur le canal de démo de tbf à 50 m/s, station 31, l'écart de H vaut
      49 kJ/kg, mais l'écart effectif 5,9 kJ/kg, face à un Vm²/2 de 3,0 kJ/kg.
    - Sur ko_impeller_1 à 100 m/s, le diagnostic tient : 1816 J/kg face à 1528 au
      coude, 1984 face à 868 en sortie.
  - Un écart effectif au-dessus de Vm²/2 désigne la cause ci-dessus.
  - Dans une rangée, l'avertissement ne donne que Vm²/2 : la force d'aube entre dans
    le bilan.
- `Result::floor_regions` donne les mêmes suites sous forme structurée
  (`FloorRegion`). C'est la décision de Sébastien du 15 décembre : le statut reste
  strict, et le Result dit où.
  - Chaque suite donne ses stations et ses lignes de courant, ses points, les (z, r)
    du premier et du dernier, sa rangée (ou aucune dans un conduit) et son endroit en
    mots.
  - Elle donne aussi une boîte (z, r) de tous ses points au plancher, pour surligner
    la zone : le premier et le dernier point ne la bornent pas.
  - Elle donne la part de section de la station où Vm passe sous la moitié de la Vm
    moyenne de la station (`low_vm_fraction`), avec Vm et r linéaires entre les
    lignes de courant. C'est la plus grande sur ses stations.
    - Cette part converge avec le nombre de lignes de courant à partir des 11 par
      défaut : au plus environ 0,023 d'écart de 11 à 31 lignes, et environ +0,01 de
      41 à 61 stations. Sur le canal de démo de tbf à 50 m/s, la suite au shroud
      dans le rotor donne 0,207, 0,242, 0,258, 0,252 et 0,248 pour 6, 8, 11, 16 et
      21 lignes.
    - La première version (55f92ee) donnait la part des tubes voisins des points au
      plancher. Elle dépendait du maillage : 0,36, 0,24 et 0,16 de la section pour 6,
      11 et 21 lignes, et une part de débit de 1/(n − 1) par ligne au plancher.
    - Une fraction plus basse ne converge pas. Elle tombe dans le creux voisin de la
      ligne au plancher, que les lignes ne résolvent pas : sa Vm baisse quand on
      raffine (15, 11 et 8 m/s pour 6, 11 et 21 lignes). À 0,3, la part passe de 0,072
      à 0,125 entre 11 et 21 lignes.
    - Le prix : un profil valide a aussi des zones lentes. Le canal de démo à 80 m/s
      donne 0,105, Rotor 37 au point nominal 0. La part mesure la taille de la zone
      lente, pas le décollement : ce sont les points au plancher qui le disent.
    - Sur ko_impeller_1 à 100 m/s, la part vaut 0,45 au coude et 0,16 en sortie.
  - Elle donne enfin le Vm²/2 moyen et, dans un conduit, l'écart d'enthalpie effective
    en travers de sa première station.
  - L'avertissement est écrit à partir de `floor_regions`, ses quatre premières
    suites : les deux ne peuvent pas diverger. Sans suite, il est vide.
  - `Result` n'est pas exposé en Python : pas de binding à changer.
- Point ouvert : un modèle de mélange en envergure (Adkins et Smith, Gallimore)
  réduirait l'écart d'enthalpie en aval des roues. C'est lui, plutôt qu'un réglage du
  solveur, qui rendrait un tel retour calculable.
