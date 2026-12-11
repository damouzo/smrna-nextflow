# Plan de retomada — smRNA-nextflow (constructo P0 verificado + backlog)

> Fichero de plan. No es código. Ejecutar con un agente con permisos de escritura (Code).
> Repo: `/data/BCI-KRP/projects/smrna-nextflow`

## Contexto (dónde estamos)

- Último commit: `31abfb3 update: biotype metrix`. **Todo lo posterior está SIN COMMITEAR** (`git status` muestra `M` en `bin/*`, `modules/*`, `main.nf`, `nextflow.config`, `assets/params.yaml`). Incluye la ronda del informe (1–4) y todo P0.
- Estilo del repo: DSL2 plano, sin tests, sin `conf/` partido, sin nf-core template; un script R por etapa con `optparse`; nada hardcodeado (todo por `params`); `plan_idea.md` es el spec congelado; `task.todo` es el diario.
- **No ejecutar `nextflow run` aquí**: lo lanza el usuario. Verificación barata = relectura + parseo en el contenedor:
  `singularity exec --bind /data /gpfs/scratch/qp241615/.singularity_cache/ghcr.io-damouzo-smrna-nextflow-latest.img Rscript -e 'parse("<script>.R")'`
  (el render HTML autocontenido se queda sin memoria en el nodo de login: pandoc error 137).

### Ya implementado (sin verificar en run real)
- **Rondas informe 1–4** (`report.Rmd` + módulos): fix de deps de DT (tablas en blanco), Summary solo bullets, toggles, read-more `<details>`, filtros por columna (`filter="top"`), `dom="tp"`/`ftp`, `autoWidth=FALSE`, PCA con clean/flagged + color `group` en `all`, isomiRs por muestra/grupo/contraste + botonera de tablas DE, functional con `targets`, top-unassigned en toggles, **informes por contraste desactivados** (`render_reports.R`), `plan_idea.md` §M5 desactualizado.
- **P0 constructo** (esta ronda):
  - `probe_sequences` (multilínea `id secuencia`) en `params.yaml`; vacío = sin constructo. Ejemplo en `assets/params.yaml`; valor real en `/data/BCI-KRP/projects/CRUK_DDX41_DHX34/analysis/smRNAseq/batch_2026_04/smrna_nextflow/params.yaml`.
  - Matching 5'-anclado (sonda y revcomp), 3' libre, ≤1 mismatch, read puede ser más largo/corto (`match_construct()` en `build_counts.R` y `biotype_full.R`).
  - `construct` como clase propia (restada de `unmapped`; `read_class` la etiqueta primero).
  - Composición con 3 denominadores (**endógenas** principal / todas / anotadas), cada vista resescalada a 100 %; TSV `composition_by_sample_3views.tsv` y `composition_delta_3views.tsv`; figuras % por vista (botonera) y conteos intactos.
  - Flags: `LOW_MIRNA_FRAC` sobre denominador endógeno (`mirna_frac_endogenous`); `pass_qc` solo por exclusión (D. SEQ / CONSTRUCT_FRAC son anotación); `CONSTRUCT_FRAC` con `qc_max_construct_frac`.
  - Informe: Limitaciones (constructo/dilución, fragmentos, no comparar clases, modificaciones); QC overview con código `CF`; resumen "N de exclusión (+M solo anotación)".
  - Wiring: `probe_*` a BUILD_COUNTS y BIOTYPE_FULL; `qc_max_construct_frac` a QC_COMPOSITION y `thresholds_used.tsv`; `params.probe_* ?: ''` en `main.nf` (fix del `val null`).

## Paso 0 (BLOQUEANTE) — Confirmar el run y aceptar P0

El run se relanzó tras el fix `val null` en `main.nf`. Al terminar, verificar sobre el run real:

- [ ] **DE de miRNAs intacto**: `deliverables/de/de_summary.tsv` y un `de_master.tsv` idénticos a antes (`diff`/`md5sum`).
- [ ] **Composición**: las 3 vistas suman **100 %**; botonera *endogenous/all/annotated* en *Stacked composition: percent*; conteos igual.
- [ ] **Top unassigned**: en sh1/sh2 ya **no** salen variantes del shRNA (ahora `construct`); Scramble con fracción pequeña pero no nula (~1 %).
- [ ] **Flags**: `run_info/qa_report.tsv` con **6 `pass_qc=FALSE`**; Exp8/Exp9 (MSCline sh1) y NB4 sh2 como **anotación** (`CONSTRUCT_FRAC`/`DOMINANT_SEQ`), no exclusión.
- [ ] **QC**: revisar si cambian las sh1 marcadas por `LOW_MIRNA_FRAC` (ahora endógeno).
- [ ] **Informe**: se genera entero; aparece la clase `construct` en *Composition tables* y `construct_frac` en *Per-sample QC*.
- [ ] Pegar de vuelta al usuario: cabeceras de las tablas, recuento de filas y rutas publicadas.

Si algo falla → volver a Code con el error exacto y `.nextflow.log`.

## Paso 1 — Cerrar P0 (commit + spec)

- [ ] **Commitear** (el usuario lo dice/lo hace; no commitear sin pedirlo):
  1. `fix/construct: P0 clase construct + 3 denominadores + flags` (bin/build_counts.R, bin/qc_composition.R, bin/biotype_full.R, main.nf, modules/*, nextflow.config, assets/params.yaml).
  2. Ronda informe (bin/report.Rmd, bin/render_reports.R, bin/isomir_profile.R, bin/functional.R, bin/contrast_comparison.R, bin/deseq2_group.R) — o repartida por tema.
- [ ] **Actualizar `plan_idea.md`**:
  - §M5 (líneas ~293–297): los **informes por contraste quedan desactivados** (plantilla conserva el ámbito `contrast`, reactivable). Decidir con el usuario si se actualiza el spec o se revierte el cambio.
  - §M9 (líneas ~332–341): anotar que el mismo matching (5'-anclado, 3' libre, ≤1 mismatch) se reutiliza para la **clase `construct`** en `build_counts.R`/`biotype_full.R`; nuevo parámetro `probe_sequences` (tabla de params ~línea 148) y `qc_max_construct_frac`.
  - §M2/M6 (composición): los **3 denominadores** (endógenas/todas/anotadas).
  - Anotar la decisión de **congelar v1.0 tras P0** (si el usuario lo confirma).
- [ ] Actualizar `task.todo` (ya hay bloque “P0 – construct”); borrar el “pendiente” cuando el run esté aceptado.

## Paso 2 — Backlog prioritario (P1, barato, no cambia el DE principal)

1. **isomiRs coherentes**: en `bin/isomir_profile.R` usar los **mismos size factors** que el DE de miRNA (estimar sobre la matriz de miRNA y `setSizeFactors` antes de `DESeq`). Solo afecta a `deliverables/isomir/`.
2. **Estadística de composición honesta** (informe + `biotype_full.R`): **mediana + puntos por muestra** (no solo medias en pp); para clases pequeñas (snRNA, Y_RNA) **log2 ratio de proporciones**; **sin p-values** con n=3 (descriptivo); nota de que la media de rRNA la mueven P2–P4 y un atípico.
3. **Diagnóstico de tRNA** (una vez, script de comprobación; barato y decide P2): contar cuántas `unmapped` acaban en **CCA** y alinear las **top‑50** `unmapped` contra tRNA **con huecos**. Datos: `deliverables/biotype/top_unassigned_sequences.tsv` y las FASTA colapsadas de nf-core.
4. **Contraste mirTrace ↔ M6/nosotros** (informe): tabla con umbral de discrepancia (ya existe `biotype_comparison.tsv`); **registrar la versión de miRBase de mirTrace** en `run_info/software_versions.tsv` (la de mirtop ya sale en el Audit).
5. **NB4 sh2**: investigar por qué M6 da ~5,5 pp más miRNA que mirtop (20,9 vs 15,4 en Exp7) — posible mezcla de clases en M6. No implementar hasta entenderlo.

## Paso 3 — Backlog mayor (P2, v1.1)

- **Rescate de tRNA** (solo si el Paso 2.3 lo justifica): 2ª pasada sobre las `unmapped` con alineador que admita **huecos** contra tRNA de referencia. **No** subir `trim3p` global (recortaría miRNAs).
- **Nombres de familia antes del merge** (`bin/biotype_full.R` + fichero de mapeo): `URS`→gen/familia (`tRNA-Gly-GCC`, `SNORD…`, `U1`…), `gene_name` del GTF; agrupar **antes** del `bedtools merge` (el merge deja solo el primer id). Prerrequisito del modelo global y de “qué cambia dentro de cada clase”.
- **Exclusión de secuencias ya asignadas por mirtop** (cascada: cada secuencia contada una vez) — prerrequisito del modelo global.
- **Modelo global C** (sustituye al por‑clase B): un único DESeq2 con miRNA (mirtop) + familias del resto; `estimateSizeFactors(dds, controlGenes = idx_mirna)` y repetir con todos los features; marcar “robusto” = significativo y mismo signo en ambos; **exploratorio**, nunca sustituye al DE principal de mirtop.

## Paso 4 — Polish / spec (P3)

- Si algún caso lo pide: `columns.adjust()` explícito por tabla al mostrar pestaña.
- Mantener el DE de miRNA (mirtop) como único principal.

## Decisiones abiertas (confirmar con el usuario)

- ¿Se **congela v1.0 tras P0** y P1–P2 van a v1.1? (recomendado: sí).
- ¿Se permiten 1–2 nt extra antes de la sonda en el matching (p. ej. `ATTGATG…` con A extra al 5', hoy **no** casa)? (recomendado: dejar fuera por ahora).
- ¿Informes por contraste **fuera** definitivamente (actualizar `plan_idea.md`) o se reactivan?

## Riesgos / notas

- El matching del constructo está **duplicado** en `build_counts.R` y `biotype_full.R` (a propósito: scripts autocontenidos, como `corona_pal`/parser de FASTA). Si se cambia, cambiar ambos.
- `construct` se resta de `unmapped` (los shRNA no mapean a GRCh38); si `construct > unmapped` el script **avisa** y recorta.
- `probe_sequences` multilínea se pasa como `val`; si aparece más de un `val` nulo nuevo, recordar `?: ''`.
- No hay `nextflow lint` en el nodo; validar `.nf` por relectura.

## Validación (Definition of Done, sin tests)

1. `parse()` de los scripts tocados en el contenedor.
2. Test unitario de matching de constructo y de que las 3 vistas suman 100 % (plantillas en `/tmp/kilo/test_probe.R` y `/tmp/kilo/test_composition.R`, recreables).
3. **Ejecución real del usuario** sobre el batch (`sbatch submit.sh`) — es él quien la lanza; el commit se cierra tras su confirmación.

## Comando de lanzamiento

```
cd /data/BCI-KRP/projects/CRUK_DDX41_DHX34/analysis/smRNAseq/batch_2026_04/smrna_nextflow
sbatch submit.sh
```
