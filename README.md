# Biblioteca PVT

Este proyecto implementa correlaciones PVT para simulaciones de yacimiento.
Las correlaciones se definen en un DSL Ruby (`include/correlations/*.rb`) y se
transforman en C++ durante la compilación.

## Dependencias

### Sistema

En Debian/Ubuntu:

```bash
sudo apt-get install -y cmake ruby libgsl-dev libmpfr-dev libmpfrc++-dev
```

### Bibliotecas externas

1. `Aleph-w` (modernizado): <https://github.com/lrleon/Aleph-w>
2. `uconv` (modernizado): <https://github.com/lrleon/uconv>

Debe existir una build de ambas bibliotecas para enlazar `libAleph.a` y
`libuconv.a`.

## Configuración

Puede exportar variables de entorno:

```bash
export ALEPHW=/ruta/a/Aleph-w
export UCONV=/ruta/a/uconv
export JSON=/ruta/a/json   # opcional si json.hpp no está en include estándar
```

o pasar rutas explícitas a CMake.

## Compilación con CMake

```bash
cmake -S . -B build \
  -DALEPHW_DIR=/ruta/a/Aleph-w \
  -DUCONV_DIR=/ruta/a/uconv \
  -DUCONV_BUILD_DIR=/ruta/a/uconv/build \
  -DBACKPVT_BUILD_TESTS=OFF

cmake --build build -j
```

Esto genera automáticamente:

1. Headers y wrappers C++ de correlaciones desde `include/correlations/*.rb`.
2. Artefactos bibliográficos (`biblios.H`, `biblios.cc`) desde `refs.bib`.
3. `libpvt.a`.

## Tests y utilitarios legacy

Para compilar ejecutables en `tests/`:

```bash
cmake -S . -B build \
  -DALEPHW_DIR=/ruta/a/Aleph-w \
  -DUCONV_DIR=/ruta/a/uconv \
  -DUCONV_BUILD_DIR=/ruta/a/uconv/build \
  -DBACKPVT_BUILD_TESTS=ON

cmake --build build -j
```

Parte de esos binarios legacy todavía requiere ajustes adicionales de API
contra Aleph/uconv modernizados.

## Notas

1. Los `Imakefile` se mantienen solo como referencia histórica.
2. La ruta de `json.hpp` puede ajustarse con `-DJSON_PATH=/ruta`.
3. Con `BACKPVT_BUILD_TESTS=ON`, CMake intenta generar aliases heredados
   `backend-*` en el directorio de build.
