# Symulator chłodzenia pręta w oleju chłodzącym

Projekt zaliczeniowy z przedmiotu **Metody Numeryczne** (Politechnika Warszawska).  
**Autor:** Oliwer Urbaniak

Kompleksowa implementacja oraz weryfikacja numerycznego symulatora procesu gwałtownego schładzania (hartowania) metalowego pręta zanurzonego w zbiorniku z olejem chłodzącym. Wszystkie algorytmy numeryczne (całkowanie ODE, interpolacja, aproksymacja, rozwiązywanie równań nieliniowych) zostały zaimplementowane samodzielnie w środowisku **MATLAB**.

---

## Spis treści

1. [Opis fizyczny i model matematyczny](#opis-fizyczny-i-model-matematyczny)
2. [Struktura projektu i uruchomienie](#struktura-projektu-i-uruchomienie)
3. [Część 1 – Podstawowy model symulacyjny](#część-1--podstawowy-model-symulacyjny)
4. [Część 2 – Nieliniowy współczynnik przewodnictwa cieplnego $h(\Delta T)$](#część-2--nieliniowy-współczynnik-przewodnictwa-cieplnego-hdelta-t)
5. [Część 3 – Wpływ modelu $h(\Delta T)$ na przebieg chłodzenia](#część-3--wpływ-modelu-hdelta-t-na-przebieg-chłodzenia)
6. [Część 4 – Zagadnienie odwrotne i analiza wrażliwości](#część-4--zagadnienie-odwrotne-i-analiza-wrażliwości)

---

## Opis fizyczny i model matematyczny

Rozpatrywany proces polega na schładzaniu pręta o temperaturze początkowej $T_b(0) \in [800, 1200]\,^\circ\text{C}$ w zbiorniku z olejem o temperaturze początkowej $T_w(0) \in [25, 70]\,^\circ\text{C}$. W modelu przyjęto układ o parametrach skupionych (jednorodne temperatury wewnątrz obu ośrodków) oraz brak strat ciepła ze zbiornika do otoczenia w krótkim czasie cyklu ($t \le 5\,\text{s}$).

Wymianę ciepła opisuje układ dwóch sprzężonych równań różniczkowych zwyczajnych pierwszego rzędu:

$$
\begin{cases}
\dfrac{dT_b}{dt} = -\dfrac{h A}{m_b c_b} \left( T_b - T_w \right) \\[8pt]
\dfrac{dT_w}{dt} = \dfrac{h A}{m_w c_w} \left( T_b - T_w \right)
\end{cases}
$$

### Parametry bazowe symulacji

| Parametr | Symbol | Wartość | Jednostka |
| :--- | :---: | :---: | :---: |
| Współczynnik przewodnictwa cieplnego | $h$ | $160$ | $\text{J}/(\text{s}\cdot\text{m}^2\cdot\text{K})$ |
| Powierzchnia wymiany ciepła pręta | $A$ | $0{,}0109$ | $\text{m}^2$ |
| Masa pręta | $m_b$ | $0{,}2$ | $\text{kg}$ |
| Masa oleju chłodzącego | $m_w$ | $2{,}5$ | $\text{kg}$ |
| Ciepło właściwe metalu pręta | $c_b$ | $3{,}85$ | $\text{J}/(\text{kg}\cdot\text{K})$ |
| Ciepło właściwe oleju chłodzącego | $c_w$ | $4{,}1813$ | $\text{J}/(\text{kg}\cdot\text{K})$ |
| Temperatura początkowa pręta | $T_b(0)$ | $1200$ | $^\circ\text{C}$ |
| Temperatura początkowa oleju | $T_w(0)$ | $25$ | $^\circ\text{C}$ |
| Przedział czasu symulacji | $t$ | $[0,\, 5]$ | $\text{s}$ |

---

## Struktura projektu i uruchomienie

Projekt został zrealizowany w sposób modularny w środowisku **MATLAB**:

```text
.
├── symulator.m          # Silnik symulacyjny (metoda prosta i ulepszona Eulera)
├── approx.m             # Aproksymacja wielomianowa MNK ze standaryzacją argumentu
├── interp_newton.m      # Interpolacja wielomianowa Newtona (ilorazy różnicowe)
├── splajn.m             # Interpolacja funkcjami sklejanymi 3. stopnia (węzły równoodległe)
├── czesc_1.m            # Eksperymenty Części 1 (ode23/ode45, krok dt, walidacja, wrażliwość)
├── czesc_2.m            # Eksperymenty Części 2 (dobór stopnia MNK, porównanie metod)
├── czesc_3.m            # Eksperymenty Części 3 (porównanie 4 modeli h, macierze różnic)
└── czesc_4.m            # Eksperymenty Części 4 (quasi-Newton-Raphson, uwarunkowanie)
```

### Jak uruchomić

1. Otwórz folder z projektem w środowisku **MATLAB**.
2. Uruchom wybrany skrypt eksperymentalny w oknie poleceń (*Command Window*):
   ```matlab
   czesc_1   % Podstawowy symulator, błędy dyskretyzacji, walidacja i wrażliwość
   czesc_2   % Modelowanie nieliniowego współczynnika h(dT)
   czesc_3   % Wpływ modelu h(dT) na przebieg chłodzenia
   czesc_4   % Zagadnienie odwrotne (minimalna masa oleju) i analiza wrażliwości
   ```

---

## Część 1 – Podstawowy model symulacyjny

Zaimplementowano dwie jawne metody jednokrokowe o liniowej złożoności czasowej $O(N)$:
* **Metoda prosta Eulera** – rząd dokładności $O(\Delta t)$,
* **Metoda ulepszona Eulera (punktu środkowego)** – rząd dokładności $O(\Delta t^2)$.

### Wpływ kroku całkowania $\Delta t$ względem referencyjnego `ode45`

| Krok całkowania $\Delta t$ [s] | Max błąd – Euler prosty [$^\circ\text{C}$] | Max błąd – Euler ulepszony [$^\circ\text{C}$] |
| :---: | :---: | :---: |
| $0{,}100$ | $54{,}6972$ | $4{,}7859$ |
| $0{,}050$ | $25{,}8101$ | $1{,}0878$ |
| $0{,}020$ | $9{,}9934$ | $0{,}1646$ |
| $0{,}010$ | $4{,}9455$ | $0{,}0404$ |
| $0{,}001$ | $0{,}4900$ | $0{,}0004$ |

![Przebieg bazowy](<img width="3590" height="1839" alt="Czesc1Przebiegbazowy" src="https://github.com/user-attachments/assets/9cf992a7-1060-4c81-b662-a843042d44f6" />
)
![Wpływ kroku dt](<img width="3599" height="1838" alt="Czesc1Wplywkrokudt" src="https://github.com/user-attachments/assets/7b596227-8bd3-4390-9f6c-53f3dc57f70e" />
)

### Kluczowe wnioski
* Różnica między obiema metodami staje się wyraźnie zauważalna wizualnie dla $\Delta t \ge 0{,}02\,\text{s}$. Dla kroku $\Delta t = 0{,}001\,\text{s}$ błąd metody ulepszonej wynosi zaledwie $0{,}0004\,^\circ\text{C}$.
* Błędy zaokrągleń arytmetyki podwójnej precyzji (`double`, $\varepsilon_m \approx 2{,}22 \cdot 10^{-16}$) są pomijalne ($\sim 10^{-13}\,^\circ\text{C}$).
* W stanie ustalonym ($t = 5\,\text{s}$) model wykazuje wysoką zgodność z pomiarami eksperymentalnymi (błędy $\le 0{,}23\,^\circ\text{C}$). W fazie dynamicznej ($t = 2\,\text{s}$) rozbieżności sięgają $2{,}03\,^\circ\text{C}$ (uproszczenia modelu, stałe $h$, bezwładność termopar).
* Analiza wrażliwości w fazie dynamicznej ($t = 0{,}5\,\text{s}$, zaburzenie $+1\%$) potwierdza dobre uwarunkowanie modelu ($\text{cond}(p) < 1$ dla wszystkich parametrów; największy wpływ mają $m_b, c_b, T_b(0), h, A$ z $\text{cond} \in [0{,}91;\, 0{,}97]$).

---

## Część 2 – Nieliniowy współczynnik przewodnictwa cieplnego $h(\Delta T)$

Na podstawie 12 nierównoodległych punktów pomiarowych w zakresie $\Delta T \in [-1500,\, 2000]\,^\circ\text{C}$ porównano trzy samodzielnie zaimplementowane metody:

| Metoda | Błąd średni $bl$ [$\text{W/m}^2$] | Max błąd bezwzględny [$\text{W/m}^2$] | Max błąd względny [\%] |
| :--- | :---: | :---: | :---: |
| Interpolacja Newtona (st. 11) | $6{,}88 \cdot 10^{-8}$ | $2{,}38 \cdot 10^{-7}$ | $0{,}0000$ |
| Aproksymacja MNK (st. 5) | $2{,}0048$ | $4{,}7903$ | $2{,}8514$ |
| Funkcja sklejana 3. st. ($h_x = 50$) | $0{,}0047$ | $0{,}0162$ | $0{,}0101$ |

![Porównanie metod w pełnym zakresie](<img width="3594" height="1621" alt="Czesc2MetodyPelny" src="https://github.com/user-attachments/assets/ca7af048-3256-4a96-b70e-c5a8330f282d" />)

### Kluczowe wnioski
* **Interpolacja Newtona (odrzucona):** wysoki stopień wielomianu i nierównomierne węzły wywołują gwałtowny efekt Rungego między punktami pomiarowymi.
* **Funkcja sklejana 3. stopnia:** najdokładniej odwzorowuje węzły pomiarowe ($bl = 0{,}0047$), lecz wymaga sztucznego przeliczenia danych na siatkę równoodległą ($h_x = 50\,^\circ\text{C}$).
* **Aproksymacja MNK ($m = 5$) – wybrana metoda główna:** działa bezpośrednio na oryginalnych danych pomiarowych, zapewnia gładki przebieg bez oscylacji (przeuczenie występuje od $m \ge 6$) i najlepiej zachowuje się w zakresie roboczym $\Delta T \in [0, 1200]\,^\circ\text{C}$.

---

## Część 3 – Wpływ modelu $h(\Delta T)$ na przebieg chłodzenia

Zbadano wpływ wyboru modelu $h(\Delta T)$ na przebiegi $T_b(t)$ i $T_w(t)$ (złożoność $O(N \cdot C_h)$).

### Macierz maksymalnych różnic $\max|T_{b,i}(t) - T_{b,j}(t)|$ [$^\circ\text{C}$] (wariant bazowy)

| Model $h$ | Stałe $h=160$ | Newton | MNK ($m=5$) | Splajn |
| :--- | :---: | :---: | :---: | :---: |
| **Stałe $h=160$** | $0{,}0000$ | $6{,}62 \cdot 10^{14}$ | $27{,}5092$ | $28{,}1963$ |
| **Newton** | $6{,}62 \cdot 10^{14}$ | $0{,}0000$ | $6{,}62 \cdot 10^{14}$ | $6{,}62 \cdot 10^{14}$ |
| **MNK ($m=5$)** | $27{,}5092$ | $6{,}62 \cdot 10^{14}$ | $0{,}0000$ | $2{,}8949$ |
| **Splajn** | $28{,}1963$ | $6{,}62 \cdot 10^{14}$ | $2{,}8949$ | $0{,}0000$ |

![Wpływ nieliniowości dla różnych przypadków](<img width="3583" height="1843" alt="Czesc3RoznicaPrzypadki" src="https://github.com/user-attachments/assets/99c92768-df00-47a2-96b7-3c07cbe7b234"/>
ng)

### Kluczowe wnioski
* **Interpolacja Newtona** prowadzi do całkowitej niestabilności numerycznej (`NaN`) wskutek generowania niefizycznych wartości $h(\Delta T)$.
* **MNK ($m=5$) oraz Splajn** są niemal równoważne fizycznie (średnia różnica zaledwie $0{,}4624\,^\circ\text{C}$).
* Uwzględnienie nieliniowości przyspiesza chłodzenie w fazie dynamicznej ($t \approx 0{,}27\,\text{s}$) o nawet $27{,}5\,^\circ\text{C}$ względem modelu ze stałym $h = 160$, przy czym skala efektu rośnie wraz z początkową różnicą temperatur $\Delta T(0)$.

---

## Część 4 – Zagadnienie odwrotne i analiza wrażliwości

Wyznaczono minimalną masę oleju chłodzącego $m_w$ potrzebną do schłodzenia pręta ($m_b = 0{,}25\,\text{kg}$, $c_b = 0{,}29\,\text{J}/(\text{kg}\cdot\text{K})$) do temperatury $T_{\text{cel}} = 125\,^\circ\text{C}$ w czasie $t_{\text{cel}} = 0{,}7\,\text{s}$, wykorzystując metodę **quasi-Newtona-Raphsona** z ilorazem różnicowym ($\Delta m_w = 10^{-5}\,\text{kg}$, dokładność $d = 10^{-6}\,^\circ\text{C}$, złożoność $O(k \cdot N)$).

### Wynik i zbieżność
* **Wyznaczona minimalna masa oleju:** $m_w = \mathbf{0{,}186395\,\text{kg}}$ (pełna zgodność z analitycznym bilansem cieplnym stanu ustalonego).
* **Wpływ punktu startowego:** dla $m_{w0} = 0{,}5\,\text{kg}$ metoda jest rozbieżna (przeskok na ujemne masy); dla $m_{w0} = 0{,}1\,\text{kg}$ (spełniony warunek Fouriera) zbiega kwadratowo w **6 iteracjach**.
* **Wrażliwość na $\Delta m_w$:** stabilna zbieżność w 6 iteracjach dla $\Delta m_w \in [10^{-11};\, 10^{-5}]\,\text{kg}$; poniżej $10^{-13}\,\text{kg}$ narastają błędy zaokrągleń.

### Analiza wrażliwości fizycznej w punkcie $m_w = 0{,}186395\,\text{kg}$ ($+1\%$)

| Parametr $p$ | $T_b^{\text{zab}}$ [$^\circ\text{C}$] | $\Delta T_b$ [$^\circ\text{C}$] | Wsp. uwarunkowania $\text{cond}(p)$ |
| :---: | :---: | :---: | :---: |
| $A$ | $124{,}999999$ | $-0{,}000001$ | $0{,}0000$ |
| $m_b$ | $125{,}914117$ | $+0{,}914117$ | $0{,}7313$ |
| $c_b$ | $125{,}914117$ | $+0{,}914117$ | $0{,}7313$ |
| $m_w$ | $124{,}093401$ | $-0{,}906599$ | $0{,}7253$ |
| $c_w$ | $124{,}093401$ | $-0{,}906599$ | $0{,}7253$ |

![Przebieg dla wyznaczonej masy oleju](<img width="3597" height="1616" alt="Czesc4WyznaczenieMasy" src="https://github.com/user-attachments/assets/a89a9949-ef1e-4f21-a6a2-1958e4618dd5" />
)

Problem jest dobrze uwarunkowany ($\max \text{cond} = 0{,}7313 < 1$), a o temperaturze końcowej decydują wyłącznie pojemności cieplne pręta ($m_b c_b$) i oleju ($m_w c_w$).
