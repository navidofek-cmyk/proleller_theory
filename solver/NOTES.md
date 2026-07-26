# Poznámky & roadmap — propvlm

## ★ Volný úplav: doiterovat šroubovici uvnitř iterace řešiče
Dnes je úplav **předepsaný (rigidní)** — rozteč `Va/Ω`, pevný tvar. Cílová
myšlenka: **během každé iterace řešiče doiterovat i samotnou šroubovici**, ne jen
cirkulaci Γ. Tedy jedna iterace = {vyřeš Γ na aktuálním tvaru → posuň uzly úplavu
podle indukované rychlosti → přepočti} a to celé konverguje dohromady.

```
opakuj:
  Γ      = solve(A(wake), b)              # 1. cirkulace na aktuálním tvaru úplavu
  pro každý uzel šroubovice:
      v  = onset + induced(uzel, Γ)       # rychlost v uzlu
      uzel += v * dt                      # 2. uzel se posune (relaxace tvaru)
  A      = rebuild(wake)                  # 3. geometrie se změnila → nová matice
  konec, když |ΔΓ| < tol  A  |Δwake| < tol
```

Rozdíl proti dnešku: tvar spirály (rozteč, kontrakce, rollup) **vyplyne z fyziky**,
ne z předpisu. Zachytí kontrakci brázdy a svinutí špičkového víru.

---

## Související otevřené body (z diskuse)

- **Daleký úplav — pravý uzávěr.** Dnes jen jeden rovný segment. Nahradit
  **polo-nekonečnou šroubovicí / vírovým válcem** — nese konečnou axiální indukci
  „rozvinuté brázdy" (slipstream). Bez toho se podhodnotí indukce → špatný tah.
- **Konvergence ψ_max.** Auto-prodlužovat délku blízkého úplavu (počet otoček),
  dokud `Δ(tah) < tol`. Nízké J → víc otoček, vysoké J → míň.
- **Jádro víru (Lamb–Oseen / Vatistas).** Regularizovat `1/r³ → 1/(r²+r_c²)^{3/2}`.
  Stabilizuje near-field při volném úplavu a udělá integrand hladkým → otevře
  Romberg/Gauss na hladkou dalekou část (near-field zůstává analytický).
- **Pravidlo ¼–¾ (Pistolesi).** Near-field indukce ~ `1/vzdálenost`; ¼–¾ tu
  vzdálenost fixuje tak, aby jeden panel reprodukoval 2D teorii. Hlídat při
  změnách diskretizace — je to citlivé místo.
- **Stlačitelnost (bez rázů).** Prandtl–Glauert po sekcích: `cl → cl/β`,
  `β=√(1−M(r)²)` s lokálním Machem; hlídat `M_tip < M_crit`. Odpor `cd` neměnit.
- **Reálná polára.** Nahradit `cd = cd0 + k·cl²` tabulkou `cl(α), cd(α)`
  (XFOIL / NACA) s interpolací podle lokálního α a Re(r).

---

## Scénáře (k doprogramování)
- **A — zadaný tah:** dané T*, Ω, B, polára, D∈[Dmin,Dmax] → max η.
- **B — zadaný výkon:** dané P*, Ω, B, polára, D∈[Dmin,Dmax] → max tah.
  Pozn.: při fixním P* a Va je `T = η·P*/Va`, takže **max tah ⟺ max η** (jeden cíl).
- Návrhové proměnné navíc oproti dnešku: **průměr D** jako gen.
- Referenční případ: n=2000 rpm, D=1,6 m, P=100 kW, V=200 km/h, cd/cl=0,02
  → J=1,04, tip Mach 0,52, odhad tahu ≈ 1550 N (η≈0,86).
