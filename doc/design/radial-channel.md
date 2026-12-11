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

**Conclusion : le travail est dans l'API (`make_case`) et dans l'aube-à-aube, pas dans
le cœur méridien.** Le cœur sera tout de même validé sur un cas radial (§ 4), car il
n'a jamais tourné sur des stations axiales.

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
    /// The inlet and the outlet stations; by default, see below
    std::optional<Station> inlet_station;
    std::optional<Station> outlet_station;
    Inlet inlet; Gas gas; Options options;
};
```

- **Entrée et sortie par défaut.**
  - Si les deux carters ont un z croissant (seul cas accepté aujourd'hui), on garde
    le comportement actuel : z constant en `max(z début)` et `min(z fin)`.
  - Sinon, ce sont les segments entre les bouts des carters, pieds {0, 0} et {1, 1}.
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
- On pourra ajouter ensuite `std::optional<Station> le, te`, des bords donnés par leurs
  pieds sans trace. Ce n'est pas nécessaire à tbf : il passe des traces.

### 2.4 Ordre le long du canal

- Les stations dures (entrée, bords dans l'ordre des rangées, sortie) doivent avoir des
  pieds **strictement croissants** sur le moyeu et sur le carter.
- Deux stations dures consécutives ne doivent pas se couper. Le test porte sur leurs
  polylignes (≈ 100 points), et non plus sur z point par point.
- Les rangées restent données dans l'ordre de l'écoulement. tbf les triera par le pied
  de leur BA sur le moyeu, plus par `zStart`.
- Le test « une station sort du canal » devient un test d'appartenance au polygone du
  canal (moyeu, sortie, carter à rebours, entrée), au lieu de `r_hub(z) < r < r_shroud(z)`.

### 2.5 Compatibilité

- **Aucune rupture de source.** Tous les champs actuels gardent leur sens.
- **Cas axiaux et mixtes** (carters à z croissant, sans `inlet_station`/`outlet_station`) :
  les carters y sont suivis par z, comme avant. Grilles et solutions sont **identiques
  bit à bit** : vérifié sur Rotor 37 (grille et solution), sur un moyeu bossu avec une
  trace couchée et sur les traces hors carters. La répartition en abscisse curviligne
  ne vaut donc que pour les autres canaux.
- **Un cas refusé aujourd'hui deviendra accepté :** une trace de bord qui ne croise pas
  le canal en z mais le croise géométriquement (il faut alors une entrée ou une sortie
  par ses pieds, ou des carters non monotones en z).
- Pour tbf, la migration est simple :
  - passer `inlet_station`/`outlet_station` depuis ses `StationFeet` ;
  - trier les rangées par le pied de leur BA ;
  - abandonner le repli `zStart`/`zEnd`. En abscisse curviligne, un bord sans trace est la
    droite z = cte : elle est refusée si un carter atteint ce z plus d'une fois, comme le
    BF du centrifuge à z = L, où le moyeu reste à ce z sur toute sa partie radiale.

### 2.6 Écarts à la proposition (implémentation)

- `Station::shape`, quand il est donné, définit la station (coupée ou prolongée aux
  carters, comme une trace) : les pieds ne servent pas.
- Côté d'un carter : en abscisse curviligne, c'est la distance signée au point le plus
  proche de la courbe (projection affinée sur la courbe, pas sur sa polyligne), à la
  tangente au-delà des bouts. En mode z, c'est r − r(z), comme avant. Ce test sert à
  couper les traces, à orienter une trace et à vérifier que les stations restent dans
  le canal.

## 3. Aube-à-aube (`streamtube.h`, `BladeToBladeCurvatureSolver`)

- `PH = atan2(dR/dM, dZ/dM)` au lieu de `atan(dR/dZ)`. C'est valable en radial et
  quand z décroît.
- **Épaisseur de la nappe.** On passe l'épaisseur b normale à la ligne de courant
  (`setThickness(b)`). Le débit devient `ρ W cos β · b · r`, au lieu de `cos φ · τ`
  avec τ = b / cos φ.
  - `setDr` reste comme alias (b = τ |cos φ|) pour les appelants actuels.
  - `make_b2b_case` ne refuse plus les lignes quasi radiales.
- **À vérifier dans le code :** les autres usages de `CP`, `SP` et `G4`. Les termes en
  sin φ (Coriolis, 2ω r sin φ cos β) sont déjà généraux.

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
   - On vérifie : la convergence, le travail d'Euler cohérent avec l'angle de sortie,
     r·Vu conservé dans le diffuseur, et le débit.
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
- Les cas test de yams utiliseront la convention yams (angles de signe opposé à ceux
  de tbf). **tbf doit corriger le signe de son côté.**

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
- **Bogue antérieur corrigé :** `BladeToBladeCurvatureSolver` n'initialisait pas `omg`
  ni `Mf`. Sans `setRotationSpeed`, la convergence changeait d'un calcul à l'autre.

## 6. Splitter : aube équivalente ou deux aubes dans un canal (à trancher)

Le splitter n'est pas implémenté dans cette branche. Voici les deux options.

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

**Recommandation : A.**

- En méridien, B se ramène à A : un seul angle par point.
- B coûte une refonte du modèle de données pour un résultat identique.
- A ne prend son sens qu'avec le blocage (épaisseurs) ou un modèle de glissement en
  sortie de roue. Il faudrait donc les ajouter à l'API en même temps.

**En attendant, côté tbf :** ignorer le splitter dans le calcul méridien, avec un
avertissement. Son effet n'y serait pas représenté de toute façon.
