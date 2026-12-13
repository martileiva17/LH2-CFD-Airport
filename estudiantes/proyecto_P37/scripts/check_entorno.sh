#!/bin/bash
# Verificación del entorno (sesión 2026-12-06): OpenFOAM v2506 cargado, sin restos de OpenFOAM 14,
# solver compilado contra v2506, hash del solver y paquetes de Python.
# Uso (desde cualquier carpeta, en una terminal con ~/.bashrc cargado):
#   bash estudiantes/proyecto_P37/scripts/check_entorno.sh
REPO="$(cd "$(dirname "$0")/../../.." && pwd)"
ok=1
say() { printf "  %-5s %s\n" "$1" "$2"; if [ "$1" = FAIL ]; then ok=0; fi; return 0; }

echo "Entorno: $REPO"
[ "$WM_PROJECT_VERSION" = v2506 ] && say PASS "WM_PROJECT_VERSION = v2506" \
                                    || say FAIL "WM_PROJECT_VERSION = '${WM_PROJECT_VERSION}' (esperado v2506)"
for c in blockMesh wmake mpirun; do
    p=$(command -v $c) && say PASS "$c -> $p" || say FAIL "$c no encontrado"
done
SOLVER="$FOAM_USER_APPBIN/chtMultiRegionCompressibleInterFoam"
[ -x "$SOLVER" ] && say PASS "solver -> $SOLVER" || say FAIL "solver no compilado en \$FOAM_USER_APPBIN"

# Restos de OpenFOAM 14 (no soportado) en el entorno o en las librerías del solver
n14=$( { env; [ -x "$SOLVER" ] && ldd "$SOLVER"; } 2>/dev/null | grep -c -i openfoam14)
[ "$n14" -eq 0 ] && say PASS "sin rastros de OpenFOAM 14 (entorno y ldd del solver)" \
                 || say FAIL "$n14 líneas con openfoam14 en el entorno o en ldd del solver"
[ -x "$SOLVER" ] && { nf=$(ldd "$SOLVER" | grep -c "not found");
    [ "$nf" -eq 0 ] && say PASS "ldd: todas las librerías encontradas" || say FAIL "ldd: $nf librerías no encontradas"; }

h=$(git -C "$REPO" log -1 --format=%h -- OpenFOAM/solvers/chtMultiRegionCompressibleInterFoam)
say info "hash del solver: $h (Bitácora 2026-11-27: bd9f4a91; si cambió, recompilar y repetir el tutorial)"

python3 - <<'EOF'
import importlib
for m in ("numpy", "matplotlib", "scipy", "CoolProp"):
    try:
        mod = importlib.import_module(m); print(f"  PASS  python3: {m} {mod.__version__}")
    except ImportError:
        print(f"  FAIL  python3: falta {m}")
EOF

lscpu 2>/dev/null | awk -F: '/^Core\(s\) per socket/{c=$2} /^Socket\(s\)/{s=$2} END{printf "  info  núcleos físicos: %d (usar --np <= este número)\n", c*s}'
[ $ok = 1 ] && echo "ENTORNO OK" || echo "HAY FALLAS"
