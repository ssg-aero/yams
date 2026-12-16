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
  encore croissant : sur le gabarit de tbf non prolongé, avec Wiesner et les options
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
- **Nouveaux avertissements :** `Result::warnings` (stations obliques, Wiesner près de
  r₁/r₂ = 1 ; § 1 et § 2.8). Le statut ne change pas.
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
    tournent. Sur le gabarit centrifuge non prolongé, avec Wiesner et les options par
    défaut, cos(φ + γ) minimal 0,88 au lieu de 0,70, et 262 itérations au lieu de
    458 ;
  - trier les rangées par le pied de leur BA ;
  - remplacer le repli `zStart`/`zEnd` par les pieds des bords (`BladeRow::le` /
    `te`, § 2.3). En abscisse curviligne, un bord sans trace ni pieds est la droite
    z = cte : elle est refusée si un carter atteint ce z plus d'une fois, comme le BF
    du centrifuge à z = L, où le moyeu reste à ce z sur toute sa partie radiale ;
  - Wiesner passé à toutes les rangées : `Slip::centrifugal_only` (§ 2.8) ;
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

### 2.8 Glissement en sortie de rangée (aube équivalente)

En mode DIRECT, β de sortie = angle métal : sur une roue centrifuge, le travail est
surestimé de 10 à 20 %, et un critère « travail d'Euler cohérent avec l'angle de
sortie » serait vrai par construction. Le glissement entre donc dans le périmètre.

```cpp
/// The slip at a row's trailing edge: Vu2 = sigma U2 + Vm2 tan(kappa2)
struct Slip
{
    /// sigma(l) in [0, 1], l in [0, 1] from hub to shroud; when not given,
    /// Wiesner's model (wiesner_slip), for centrifugal impellers only
    std::function<double(double)> factor;
};
double wiesner_slip(double kappa2, double z, double r1, double r2);
struct BladeRow
{
    ...                              // the fields of today, unchanged
    std::optional<Slip> slip;        ///< none: the flow leaves at the metal angle
    /// Splitter blades of the row (equivalent blade): they count in the slip
    /// model's blade count (effective_blade_count)
    size_t splitter_count{};
    /// The splitters' meridional length over the full blades', in ]0, 1]
    double splitter_length{1.};
};
double effective_blade_count(const BladeRow &row);
```

- **Z effectif :** Z = `blade_count` + `splitter_count` × `splitter_length`, un
  splitter comptant pour la part de sa longueur (Aungier, 2000 : z = z_FB + z_SB
  L_SB / L_FB). `splitter_length` vaut 1 par défaut (le splitter compte comme une
  aube, le comportement d'avant) ; hors de ]0, 1], `make_case` refuse.

- **Répartition du glissement le long de la rangée (`Slip::distribution`,
  2026-12-15) :** l'écart d'angle dû au glissement était ajouté linéairement du BA
  au BF (`Linear`). `StanitzPrian` suit Stanitz et Prian (NACA TN
  2421, 1951, éq. 11 à 13) : l'écoulement suit l'aube jusqu'au rayon r_x,
  ln(r_x / r₂) = −0,71 Δθ sin α (Δθ la largeur angulaire du canal entre aubes, α la
  pente de la surface de courant), puis s'en écarte selon une parabole jusqu'à la
  valeur du facteur de glissement au BF. Dans yams (`slip_weight`) :
  - le point x est celui où ∫ dm / r jusqu'au BF vaut 0,71 Δθ : c'est leur éq. 13
    sur une surface de pente constante, et cela reste défini sur un cylindre (les
    derniers 0,71 pas de la longueur de la rangée) — extension de yams, eux ne
    traitent que le radial et le mixte ;
  - Δθ = 2π / (aubes + splitters), les splitters comptés entiers (ils sont là où
    le glissement s'installe) ;
  - la parabole porte sur l'écart d'angle (β − κ) en fonction de la longueur
    méridienne, sans pente en x ; eux la posent sur sin β en fonction du rayon, avec
    la pente de l'aube en x : identique si sin κ est lui-même parabolique sur ce
    tronçon ;
  - 12 aubes, radial : les derniers 31 % du rayon ; 24 aubes : 17 %.
  - `CaseyRobinson` suit Casey et Robinson (*Radial Flow Turbocompressors*, 2021,
    § 15.7.1), les facteurs de mélange de leur code throughflow d'après Traupel et
    Wilkinson : la déviation ne s'installe que sur le dernier pas d'aube de
    longueur méridienne (le pas au rayon du BF), la moitié de la rangée au plus.
    Ils donnent le facteur d'entrée, (1 − x)³ sur un pas depuis le BA (éq. 15.41
    et 15.42), et « une approche similaire » pour la sortie : yams en prend le
    miroir, x³. Ils mélangent la vitesse tangentielle, yams l'écart d'angle.
  - Comparaison sur le gabarit centrifuge (12 aubes, 80 000 tr/min, 85 m/s), à
    mi-hauteur, r·Vu à mi-rangée rapporté à celui du BF :

    | Cas | `Linear` | `StanitzPrian` | `CaseyRobinson` |
    |---|---|---|---|
    | incompressible | 0,250, convergé | 0,329, convergé | 0,329, convergé |
    | compressible | 0,218, convergé | 0,331, 9 points au plancher | 0,331, 9 points |
    | compressible, non prolongé | 0,130, convergé | 0,230, 15 points | 0,230, 15 points |

    Travail au BF identique à 10⁻⁴ près entre les trois. Les points au plancher
    sont tous sur la ligne de moyeu, au milieu de la roue (stations 19 à 27 d'une
    rangée 11 à 44) : là où les deux répartitions non linéaires laissent
    l'écoulement suivre l'aube, elles donnent la même chose.
  - Effet : même sortie (σ, travail), mais la roue est aussi chargée que sans
    glissement jusqu'à x. Sur le gabarit centrifuge au point nominal en
    compressible, les points au plancher de Vm au moyeu dans le coude, présents
    sans glissement et absents avec `Linear`, reviennent avec `StanitzPrian`
    (`FlowReversal`) : `Linear` déchargeait toute la roue.
  - **Décision de Sébastien (2026-12-15) : `CaseyRobinson` par défaut** dans l'API
    (`Slip::distribution`). `BladeInfo::slip_distribution` reste `Linear` par
    défaut au niveau du solveur.
- **Revue indépendante de la branche (2026-12-15), corrections :**
  - corrélation de déviation : son signe suivait la cambrure côté solveur mais le
    calage côté corrélation ; faux pour une section à cambrure opposée au calage,
    et saut de signe à cambrure nulle (−7,5° d'un côté, +7,5° de l'autre sur un
    stator d'essai). `apply_blade_info` rend maintenant `dev` avec le signe qui
    garde l'angle de la corrélation. Calage nul : les angles n'étaient plus pris
    en compte (`sgn(0) = 0`). La corrélation n'est plus évaluée sur une rangée en
    mode conception (pas encore d'angle métal).
  - aller-retour conception → direct contrôlé dans toute la rangée
    (`design.round_trip_in_row`) : 0,10° en dessin par angle de sortie ; en dessin
    par coefficient de travail, travail à 2,4·10⁻⁴ près mais jusqu'à 2,6° dans la
    rangée près du moyeu. La surface est à 0,17° des angles du dessin ; c'est la
    loi r·Vu linéaire qui charge le moyeu très tôt (angle de +72° au moyeu à
    −21° à mi-hauteur vers 40 % de la rangée), si bien qu'un déplacement des
    lignes de courant de 1 % de la hauteur change l'angle lu de 1,5°. **Loi de
    charge à revoir avant un dessin réel** (répartition de r·Vu le long de m
    donnée par l'utilisateur, par exemple).
  - pente dδ/di de Lieblein : vérifiée dans Aungier (Axial-Flow Compressors,
    éq. 6-76 et 6-77, d'après NASA SP-36). C'est la pente *au point de
    référence*, (∂δ/∂i)\*, et la déviation est linéaire en incidence : β1 y est
    l'angle d'entrée de l'incidence de référence, non l'angle réel. Corrigé
    dans `dev_cmp_ax` (écart de quelques centièmes de degré aux incidences
    usuelles). Les autres formules du chapitre 6 codées (6-10 à 6-15, 6-19 à
    6-22, 6-24, 6-25, terme 10 (1 − Wm2/Wm1)) sont conformes. Non codés : la
    pente m des cambrures en arc de cercle (6-23, seule la NACA 65 est
    utilisée), Howell modifié (6-26) pour les aubes directrices d'entrée, et
    leur absence d'effet d'incidence.
  - restent ouverts : plafond de 80° non inversé en conception ; pas d'aller-retour vérifié en compressible (le dessin du
    gabarit y finit en `FlowReversal`).
- **Modèle de glissement de Qiu (`Slip::model = SlipModel::Qiu`, 2026-12-15) :**
  Qiu, Japikse, Zhao et Anderson (J. Turbomach. 133, 041018, 2011 ; l'article est
  dans `refs/`), éq. 8 à 10, termes radial et de courbure de l'aube (`qiu_slip`) :
  σ = 1 − F π cos b sin γ / Z − F s₂ φ₂ / (4 cos b) · dβ/dm,
  F = 1 − 2 sin(π/Z) sin(π/Z + b) cos b sin γ − t₂ / (s₂ cos b),
  b la flèche arrière au BF, Z le nombre d'aubes en sortie (aubes + splitters,
  quelle que soit leur longueur), s₂ le pas, t₂ l'épaisseur au BF
  (`Slip::trailing_edge_thickness`), φ₂ = Vm₂/U₂, dβ/dm la pente de l'angle d'aube
  au BF (négative si la flèche arrière croît vers le BF : σ monte, d'autant plus
  que le débit est fort). Wiesner reste le défaut.
  - **Le facteur 2 de F :** l'éq. 6 du corps de l'article ne l'a pas, l'annexe qui
    la démontre l'a (la corde entre deux BF vaut 2 R₂ sin(π/Z)). Avec lui et une
    même épaisseur (t₂/s₂ = 0,09, non donnée par l'article) on retrouve les deux
    valeurs publiées pour les rotors d'Eckardt à 20 aubes : 0,86 (rotor O, radial)
    et 0,72 (rotor A, 30° de flèche) ; sans lui, 0,78 pour le rotor A. Von
    Backström (2019, tableau 8) et la première version de ce code suivaient
    l'éq. 6 ; relevé par la revue indépendante du 2026-12-15. La flèche entre dans
    F en positif (figure de l'annexe), alors que l'angle d'aube de l'article est
    négatif en flèche arrière.
  - **Laissés de côté :** le terme de variation de largeur de veine (éq. 10c, mis
    à zéro dans toutes les validations de l'article). Le domaine r₁/r₂ < F
    (éq. 13) n'est pas contrôlé.
  - **Direct :** σ par ligne de courant, réévalué à chaque itération avec le Vm du
    BF (`BladeInfo::slip_flow`, `slip_factor`), la pente de l'angle métal prise
    entre l'avant-dernière station et le BF. Gabarit centrifuge (12 aubes minces,
    flèche arrière qui diminue vers le BF), incompressible : σ = 0,834 / 0,818 /
    0,807 (moyeu / mi-hauteur / carter) à 85 m/s et 0,830 / 0,810 / 0,795 à
    110 m/s, contre 0,837 pour Wiesner ; travail à mi-hauteur 104 800 J/kg contre
    108 000 à 85 m/s.
  - **Conception :** la pente de l'angle métal au BF est alors celle que donne
    l'inversion en retirant l'angle de glissement. Avec le glissement installé sur
    le dernier pas (`CaseyRobinson`, `StanitzPrian`) elle est grande et σ a
    plusieurs solutions, différentes d'une ligne de courant à l'autre (0,37 à 0,91
    sur le gabarit) : **`make_case` refuse une rangée dessinée avec Qiu si la
    répartition n'est pas `Linear`**. Avec `Linear` : σ = 0,908 / 0,913 / 0,969,
    trouvé par bissection (`design_to_direct`), et l'angle rendu redonne le
    travail à 3·10⁻³ près en direct. Ces σ restent plus hauts qu'en direct sur
    l'aube du gabarit : la pente vient du dessin (r·Vu linéaire), pas d'une aube
    réelle. Wiesner est à préférer en conception.
- **Mélange de l'incidence (`Options::incidence_blending`, 2026-12-15) :** en mode
  direct, l'écoulement prenait l'angle métal dès la première station après le BA,
  toute l'incidence étant tournée là quel que soit l'espacement des stations. Avec
  l'option (fausse par défaut), l'incidence (β − κ au BA) reste dans l'angle de
  l'écoulement avec le poids (1 − x)³, x la distance méridienne depuis le BA
  rapportée à un pas d'aube au BA (2π r₁ / Z), la moitié de la rangée au plus
  (`incidence_weight`, `BladeInfo::incidence_pitch` ; Casey et Robinson, § 15.7.1,
  éq. 15.41 et 15.42 ; eux mélangent la vitesse tangentielle, yams l'angle).
  - Rotor 37 à 150 m/s (5 à 17° d'incidence) : 116 itérations au lieu de 118, le
    travail à 4·10⁻⁴ près, 3,3° des 9,5° d'incidence encore là à la première
    station à mi-hauteur. Rotor 37 à 227 m/s, gabarit centrifuge incompressible et
    compressible (85 et 60 m/s) : même statut, travail à 10⁻³ près, itérations
    égales ou 1 à 4 de moins.
- **Rangée dessinée (`BladeRow::design`, 2026-12-15) :** à la place de l'angle
  métal, le coefficient de travail ψ(l) (Vu₂ = Vu₁ + ψ U₂, r·Vu linéaire le long de
  la ligne de courant) ou l'angle relatif de sortie β₂(l). `solve` trouve
  l'écoulement puis, une fois convergé, l'angle métal qui le donne en mode direct
  avec le glissement de la rangée (`design_to_direct`, `switch_to_direct`) :
  tan κ₂ = tan β₂ + (1 − σ) U₂ / Vm₂ au BF, l'écart retiré linéairement le long de
  la rangée comme le mode direct l'ajoute. Avec Wiesner, σ dépend de κ₂ : les deux
  sont trouvés ensemble (point fixe), et σ(l) est ensuite figé dans
  `BladeInfo::slip`. La rangée est en mode direct dans `Result::solver_case`,
  l'angle métal sur la grille (`GridPoint::k`) et en surface κ(m, l) dans
  `Result::metal_angles` (`metal_angle_surface` : une surface B-spline de gbs, de
  degré 3, interpolée le long des lignes de courant puis entre elles ; à 0,17° des
  valeurs de la grille au plus sur la roue de test), à redonner comme
  `BladeRow::metal_angle`.
  - **Précision de la surface — décision de Sébastien (2026-12-15) : suffisante pour
    l'instant, on la laisse ainsi.** Elle ne repasse pas exactement par les angles
    de la grille : les points de la grille ne sont pas sur un treillis régulier en
    (m, l), et les deux rééchantillonnages (aux m moyens des stations, puis aux
    hauteurs moyennes des lignes de courant) laissent un écart. Sur la roue de
    test (11 lignes de courant, 34 stations dans la rangée) : 0,17° au plus
    (3·10⁻³ rad), près du moyeu vers 18 % de la corde, là où la hauteur relative
    des lignes de courant varie le plus ; le travail refait en direct avec la
    surface est à 4·10⁻⁴ de celui de la conception. Non mesuré sur d'autres
    machines ni avec d'autres maillages. Si cela ne suffit plus : une construction
    qui passe par les points de la grille (par exemple des stations de la rangée
    aux mêmes m sur toutes les lignes de courant), ou plus de lignes de courant.
  - Roue de test, ψ = 0,7 au moyeu, incompressible : écoulement à −37,5° au moyeu ;
    aube à −21,0° pour σ = 0,85 donné, −18,2° avec Wiesner à 12 aubes, −23,9° avec
    12 splitters de demi-longueur. Le cas relancé en direct refait le travail à
    2·10⁻⁴ près.
- **Wiesner :** σ = 1 − √(cos κ₂) / Z^0,7, κ₂ = |`metal_angle(1, l)`| l'angle métal au
  BF mesuré depuis la direction méridienne, Z le nombre d'aubes effectif.
  - Correction du rapport des rayons : si r₁/r₂ > ε = exp(−8,16 cos κ₂ / Z), alors
    σ = σ_W·[1 − ((r₁/r₂ − ε)/(1 − ε))³].
  - **Un seul r₁/r₂ par rangée**, comme chez Wiesner : r₁ et r₂ sont les rayons
    moyens quadratiques des bords, √((r_moyeu² + r_carter²)/2), pris aux pieds des
    stations du BA et du BF, fixes pendant le calcul. Par ligne de courant, r₁/r₂
    serait grand au carter : la correction y ferait chuter σ (0,826 contre 0,837 sur
    le cas centrifuge), une variation en hauteur que le modèle ne décrit pas.
  - **Domaine : roues centrifuges, 0 < r₁ < r₂.** Sinon, la correction donne σ = 0
    (rangée axiale, r₁ = r₂) ou σ < 0 (centripète), le travail dû à U perdu ou
    inversé. `make_case` **refuse** donc Wiesner sur une telle rangée
    (`invalid_argument`, « not centrifugal »). Il ne retombe pas sur σ_W sans
    correction : sur une rangée axiale, le glissement relève de la déviation (`dev`),
    et un σ_W silencieux (≈ 0,85 à Z = 12) y serait faux. Un facteur donné reste
    possible sur toute rangée.
  - Avec `Slip::centrifugal_only` (pour un appelant qui passe le même glissement à
    toutes ses rangées), une rangée non centrifuge n'a pas de glissement au lieu d'un
    refus, et `solve` l'avertit dans `Result::warnings`. `api::row_radius_ratio(pb,
    row)` donne le r₁/r₂ que prend Wiesner.
  - **Près de r₁/r₂ = 1,** une rangée à peine centrifuge est acceptée, mais la
    correction y fait tomber σ vers 0 (σ ≈ 0,25 pour Z = 12, κ₂ = 30°, r₁/r₂ = 0,95) :
    c'est hors de la base expérimentale du modèle. Au-delà de r₁/r₂ = 0,9
    (`wiesner_ratio_warning`), `solve` ajoute un avertissement à `Result::warnings`,
    qui conseille un facteur donné.
  - Pour r₁ < r₂ et ε < r₁/r₂, le terme (r₁/r₂ − ε)/(1 − ε) est dans ]0, 1[, même
    quand ε → 1 (κ₂ → 90°). σ est de plus borné à [0, 1].
  - Un facteur donné hors de [0, 1] (vérifié en 21 points de l) est refusé.
- **Application.** Le glissement est un écart d'angle au BF, réparti dans la rangée
  de 0 au BA à 1 au BF, comme la déviation de `BladeInfo::dev`.
  - Au BF : tan β₂ = tan κ₂ − (1 − σ)·U₂/Vm₂, d'où Vu₂ = σU₂ + Vm₂ tan κ₂.
  - Dans la rangée : β = κ + w·(β₂ − κ₂), où w est la fraction de m entre le BA et
    le BF. La rampe change la répartition de la charge dans la roue, pas la sortie.
  - Vm₂ est celui de l'itération précédente (retardé, comme la corrélation de
    déviation existante), figé au début de chaque itération depuis
    `fix/relaxation-stations` (#30, `SolverCase::slip_vm`) : c'est le même Vm, mais il
    ne bouge plus pendant l'équilibrage du débit de la station du BF, qui faisait
    diverger la relaxation. Vu₂ est exact à convergence.
  - Une première forme, tan β = tan κ − w·(1 − σ)·ωr/Vm avec le Vm local, a été
    écartée. Le terme en 1/Vm, grand en pied au milieu du coude (Vm ≈ 30 m/s), fait
    osciller la solution : à σ = 0,85, le cas ne converge plus en 3000 itérations.
    L'écart pris au BF convergeait en ~270 itérations, comme sans glissement (mesure
    d'avant la relaxation de #30 ; aujourd'hui, avec les options par défaut, 137
    itérations en compressible avec Wiesner, environ 150 en incompressible avec ou
    sans glissement).
  - **Plancher de Vm et plafond d'angle.** Seul Vm₂, au BF, entre dans β₂ : les
    points au plancher de Vm au milieu du coude n'y jouent pas. β₂ est plafonné à 80°
    (`cap_angle`, comme au BA). Le plafond ne tient que si Vm₂ < (1 − σ)·U₂/(tan 80° +
    tan κ₂), soit ≈ 13 m/s sur le cas centrifuge ; Vu₂ y dépasse alors σU₂ +
    Vm₂ tan κ₂. Sur les cas de test, il n'est jamais atteint (|β| ≤ 72°).
  - Au point nominal en compressible, la roue sans glissement finit en
    `FlowReversal` (§ 5 bis). Avec Wiesner, elle travaille moins, n'a plus de point
    au plancher et converge (test).
  - Dans le solveur, c'est `BladeInfo::slip(l)` → σ (une `std::function`, vide sans
    glissement).
  - **σ petit : le Vm des stations en aval du BF.** Sur la rangée à peine centrifuge
    du test `wiesner_warning` (r₁/r₂ = 0,98, Z = 20, κ₂ = −20°), σ = 0,17 : Vu₂ ≈
    Vm₂ tan κ₂, β ≈ −62° dans la rangée et le travail est presque nul. Le calcul
    convergeait ou divergeait au hasard, à 0,5 % de débit près ou d'un nombre de
    stations à l'autre (divergé à 39 et 47 stations, à −3, −2 et +5 % de débit, en
    clang -O3, -O0, -ffp-contract=off, et sous Windows). Ce n'est pas le glissement
    lui-même qui casse, mais la sécante de `compute_vm_distribution` sur les stations
    25 et 26, juste en aval du BF : `eq_massflow` n'est pas une fonction pure de Vm
    (chaque appel part de l'état que le précédent a laissé sur la station), et là, la
    pente prise sur deux évaluations à 1/1024 m/s d'écart est du bruit, de signe et
    de taille quelconques. Les pas partaient aux bornes (1e-3 et Vmi_max) et y
    cyclaient pendant les 200 itérations : la station gardait une fraction de son
    débit (32 kg/s sur 82 à l'itération 15), et le calcul divergeait quelques
    itérations plus tard (Vm 200–340 m/s, Vu −540 m/s, β au plafond).
    - Correction : une station que la sécante laisse non résolue est résolue de
      nouveau depuis son premier Vm, en gardant un encadrement (le débit croît avec
      Vm en subsonique) ; un pas de pente non positive ou hors de l'encadrement est
      remplacé par le milieu, ou, avant que les deux bornes soient connues, par Vm
      multiplié par le rapport des débits (dans un facteur 2). Une station que la
      sécante résout garde ses pas au bit près.
    - Mesure (41 stations par défaut, débit −5 à +5 % ; 31 à 51 stations) : avant,
      8, 4 et 9 cas convergés sur 11 en débit selon le build, 8, 7 et 8 sur 11 en
      stations ; après, les 22 convergent sur les trois builds, avec les mêmes
      nombres d'itérations (317 à 330 en débit, 183 à 491 en stations).
    - Les autres cas ne changent pas au bit près : sans glissement, σ donné, Wiesner
      centrifuge (152 itérations en incompressible, 139 en compressible), gabarit de
      tbf (474 en `Auto`, 261 en `ArcLength`, 257 sans les termes du gradient),
      Rotor 37. Les exceptions sont les cas où la sécante échouait déjà : Rotor 37 à
      vm 227 (`Choked` en 76 itérations, inchangé) en -O3 seulement, où l'écart reste
      sous 5e-14 en relatif ; l'hélice à cône de moyeu avec les termes du gradient
      méridien (meridional-gradient.md § 6), qui diverge plus tard (r0 = 0,07 à 51
      stations : 596 à 2257 itérations selon le build au lieu de 280 ; r0 = 0,05 :
      205 au lieu de 204). Le test `meridional_gradient_auto_rerun` passe donc à 61
      stations, où la divergence ne dépend pas du build (234 itérations).
    - Gains, là où la sécante échouait : la grille tbs `test_006` (sans aube)
      converge, en 264 itérations à `tol_rel_mf` = 1e-7, et garde son débit (7e-7) ;
      elle oscillait autour de 0,1, certaines stations portant jusqu'à dix fois le
      débit d'entrée. Le canal et le rotor de base des tests Python convergent (193
      itérations à `tol_rel_mf` = 1e-7 et 211 ; non convergés à 120 et 500 avant).
    - **Point ouvert :** la correction se prémunit de la non-pureté d'`eq_massflow`
      sans la supprimer. Sur `wiesner_warning`, la reprise est le chemin normal (3 à
      15 stations par calcul). Une suite propre prendrait la pente de la sécante
      depuis un même état restauré de la station (Vm, β retardé, propriétés du gaz),
      pour que les deux évaluations ne diffèrent que par vmi.
- **Pas de blocage :** l'API ne passe pas d'épaisseur. Un splitter de même cambrure
  agit donc par le glissement seul. L'épaisseur (et le blocage de l'aube
  équivalente) pourra venir plus tard par `BladeInfo::tb`.

#### Comparaison avec Aungier (Centrifugal Compressors, 2000, § 4.1 et 12.6)

Lu pour le glissement. Codé ensuite comme modèle distinct,
`SlipModel::Aungier` (`aungier_slip`) : la formule de base avec sin αC2, son
rapport limite et son exposant ; Wiesner et la définition de σ du code restent
inchangés.

- En direct, la pente est celle de la ligne de courant du calcul au bord de
  fuite (`BladeInfo::slip_flow`, `aungier_slip_flow`) ; en conception, celle
  de l'écoulement dessiné, σ étant ensuite figé par ligne de courant
  (`design_to_direct`, point fixe comme pour Wiesner).
- Mêmes garde-fous que Wiesner : rangée centrifuge seulement, avertissement
  au-delà de r1/r2 = 0,9, `centrifugal_only`.
- Sur le gabarit centrifuge (sortie radiale, 12 aubes, rapport de rayons sous
  les deux limites) : σ = 0,8366 à 0,8367 contre 0,8366 pour Wiesner ;
  aller-retour conception → direct à 2,4·10⁻⁴ sur le travail. Le gabarit ne
  départage donc pas les deux modèles : il faudra une roue hélico-centrifuge
  ou un grand rapport de rayons.
- Non codé : le contrôle du rapport limite pour les splitters seuls.
- Liaisons Python (`yams`) : `BladeInfo.slip`, `slip_flow`,
  `slip_distribution`, `slip_pitch`, `incidence_pitch`, l'énumération
  `SlipDistribution` et les modèles `wiesner_slip`, `aungier_slip`,
  `qiu_slip`, `aungier_slip_flow`, `qiu_slip_flow`,
  `effective_blade_count`. L'API `yams::api` (Problem, solve) n'est pas liée
  en Python : les modèles s'y posent sur `BladeInfo`.

- **Formule de base (4-7)** : σ = 1 − √(sin β2) · sin αC2 / z^0.7, β2 compté
  depuis la tangente et αC2 la pente de la ligne de courant sur l'axe.
  `wiesner_slip` n'a pas le facteur sin αC2 : identique en sortie radiale,
  glissement surestimé sur une roue hélico-centrifuge (sin αC2 < 1).
- **Rapport de rayons limite (4-9)** : ε_lim = (σ − σ\*) / (1 − σ\*),
  σ\* = sin(19° + 0,2 β2), donné comme plus proche de Busemann que
  exp(−8,16 sin β2 / z) (Sheets, repris par Wiesner et par `wiesner_slip`).
- **Correction au-delà (4-10)** : σ [1 − ((ε − ε_lim) / (1 − ε_lim))^√(β2/10)].
  L'exposant vaut 3 (Wiesner) pour des aubes radiales, 2,45 à 30° de
  couchage arrière. Pour 12 aubes à 30° : ε_lim 0,663 contre 0,555 ; σ à
  ε = 0,7 de 0,833 contre 0,808, à ε = 0,8 de 0,744 contre 0,697. Sans écart
  tant que ε < ε_lim de Wiesner (18 aubes à 30° : jusqu'à 0,675).
- **Splitters (4-11)** : z = z_FB + z_SB · L_SB / L_FB, longueurs
  méridiennes : c'est l'aube équivalente du § 6. Aungier demande en plus de
  contrôler le rapport limite pour les splitters comme pour les aubes
  complètes (splitter très court peu efficace) ; non fait ici.
- **Définition de σ (4-5)** : I_B = σ (1 − λ φ2 cot β2) − U1 Cu1 / U2²,
  soit Cu2 = σ · Cu2∞ : σ multiplie le Cu2 idéal. Le code suit la
  définition en vitesse de glissement, Cu2 = Cu2∞ − (1 − σ) U2. Les deux ne
  coïncident qu'à débit nul ou pour des aubes radiales ; à σ = 0,85,
  φ2 = 0,3 et 30° de couchage, celle d'Aungier donne 0,124 U2 de vitesse de
  glissement contre 0,15 U2 (2,6 % de U2 sur Cu2). Les σ d'Aungier ne sont
  donc pas à comparer tels quels à ceux du code. λ est son facteur de
  distorsion de sortie (blocage), sans équivalent dans le modèle de
  glissement d'ici.
- **Répartition le long de la roue** : Aungier n'en donne pas ; son calcul
  moyeu-carter prend l'angle de l'aube puis l'aube-à-aube. Pour l'entrée
  (12-40), l'angle passe de l'écoulement au bord d'attaque à celui de l'aube
  sur les premiers 15 % de la longueur, en loi quadratique sur la
  cotangente : proche du mélange d'incidence de Casey & Robinson (un pas
  d'aube, loi cubique) retenu ici.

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
       donné variable en hauteur et pour Wiesner (à 1e-4) ;
     - le travail d'Euler ΔH = ω(r₂Vu₂ − r₁Vu₁) ligne par ligne, la rothalpie
       conservée ;
     - les inégalités strictes, ligne par ligne : travail(Z = 12) < travail(Z = 12 +
       12 splitters) < travail(sans glissement). C'est l'effet du splitter ;
     - le refus de Wiesner sur une rangée axiale, et σ dans [0, 1] sur tout le domaine.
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
7. Glissement (`Slip`, Wiesner, `splitter_count`). Tests : facteur donné, Wiesner sur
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
  | Wiesner, Z = 12 | 0,837 | 107 700 (−21 %) |
  | Wiesner, Z = 12 + 12 splitters | 0,899 | 118 900 (−13 %) |
  | Wiesner, Z = 12 + 12 splitters de demi-longueur (Z = 18) | 0,877 | 115 100 au milieu (−16 %) |

  - Avec un r₁/r₂ unique (0,50, sous ε = 0,56), la correction ne s'applique pas sur
    cette roue : σ est uniforme en hauteur.
  - Au point nominal en compressible, le calcul avec Wiesner converge, sans point au
    plancher (il finit en `FlowReversal` sans glissement).
  - Vu₂ = σU₂ + Vm₂ tan κ₂ est vérifié à 1e-4, et le calcul converge dans les trois
    cas : en ~270 itérations avant la relaxation de #30, en 151 à 153 aujourd'hui avec
    les options par défaut (149 à 151 sans les termes du gradient méridien). Au point
    nominal en compressible avec Wiesner : 137 itérations.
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
  - Wiesner corrigé calculé à la main (κ₂ = 0, Z = 12, r₁/r₂ = 0,8) : σ = 0,651048.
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
| Déviation / glissement | facteur de glissement (Wiesner, Stodola) à Z effectif : Z + Z_s·(longueur du splitter / longueur de l'aube) ou Z + Z_s, au choix de la corrélation ; un seul point d'application | deux déviations qu'il faudrait combiner : pas de sens en axisymétrique |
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

- Le canal : entrée axiale, roue (80 000 tr/min, 5 aubes, β2 = −30°, Wiesner), diffuseur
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
  glissement de Wiesner le réduit (sans lui, 53 points).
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
