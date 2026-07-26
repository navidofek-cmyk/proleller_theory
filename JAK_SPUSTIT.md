# Jak to spustit — pannel_propeller

Dva kusy: **web** (výklad + vizualizace) a **C++ solver** (výpočet + genetika).

---

## 1. WEB  (výklad, teorie, vizualizace)

Statické stránky servírované přes `uv` (Python http.server).

### Spustit
```bash
uv run python -m http.server 8080 --bind 192.168.0.163 \
  --directory /home/ivand/projects/cpp_projects/pannel_propeller/propeller_vlm_web
```
Pak otevři v prohlížeči: **http://192.168.0.163:8080/**

### Na pozadí (přežije zavření terminálu)
```bash
cd /home/ivand/projects/cpp_projects/pannel_propeller/propeller_vlm_web
nohup uv run python -m http.server 8080 --bind 192.168.0.163 \
  --directory "$PWD" >/tmp/propweb.log 2>&1 &
```

### Zastavit
```bash
pkill -f "http.server 8080"      # na pozadí
# nebo Ctrl+C, pokud běží na popředí
```

### Poznámky
- Úpravy stránek **nevyžadují restart** — http.server servíruje živě, stačí refresh.
- Stránky: Vizualizace / Teorie / Řešič / Scénáře / Genetika (odkazy nahoře).

---

## 2. C++ SOLVER  (výpočet vrtule + genetická optimalizace)

Adresář: `solver/`  — čistý C++20, jen STL + OpenMP, žádné závislosti.

### Build
```bash
cd /home/ivand/projects/cpp_projects/pannel_propeller/solver
make                # vytvoří ./propvlm
```
(nebo `cmake -B build && cmake --build build`)

### Spuštění — režimy
```bash
./propvlm help                 # nápověda: všechny režimy a přepínače
./propvlm analyze              # rozbor baseline vrtule (jeden výpočet)
./propvlm optimize             # max účinnost při stejném tahu
./propvlm design               # SCÉNÁŘ B: pohltit 100 kW → max tah
./propvlm thrust 1200          # SCÉNÁŘ A: dodat přesně 1200 N → max účinnost
```

### Přepínač volného úplavu
Přidej `free` = relaxovaný (doiterovaný) úplav místo tuhého (pomalejší, přesnější):
```bash
./propvlm design free
./propvlm thrust 1500 free
```

### Kde je co
- Každý běh nejdřív vypíše blok **KONFIGURACE** (co všechno je zaplé).
- Výstupy se ukládají do `solver/out/`:
  - `report_*.txt`  — čitelný report + **ASCII grafy** (η(J), CT/CP, twist, tětiva, Γ)
  - `report_*.md`   — markdown report
  - `surface_*.obj` — **3D střední plocha listů** (Blender / MeshLab / FreeCAD)
  - `surface_*.csv` — 3D point cloud (x,y,z)
  - `geometry_*.csv`— r/R, beta, c/R
  - `gamma_*.csv`   — rozložení cirkulace Γ(r)
  - `sweep_*.csv`   — výkonová charakteristika J, CT, CP, eta, T, P
  - `convergence_*.csv` — vývoj fitness po generacích

### Rychlé prohlédnutí výsledku
```bash
cat out/report_design.txt        # report s grafy rovnou v terminálu
```

---

## Roadmap / poznámky
Další kroky a nápady jsou v `solver/NOTES.md` (volný úplav, vírový válec,
reálná polára, D jako proměnná, hladkost twistu, …).
