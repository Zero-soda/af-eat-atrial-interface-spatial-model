#!/usr/bin/env bash
set -euo pipefail

PROJECT_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
RELEASE_ROOT="${PROJECT_ROOT}/release"
RELEASE_NAME="af_eat_atrial_spatial_model_v0.1.0"
RELEASE_DIR="${RELEASE_ROOT}/${RELEASE_NAME}"
ZIP_PATH="${RELEASE_ROOT}/${RELEASE_NAME}.zip"

rm -rf "${RELEASE_DIR}"
mkdir -p "${RELEASE_DIR}"

copy_dir() {
  local src="$1"
  local dst="$2"
  mkdir -p "${dst}"
  rsync -a \
    --exclude='.DS_Store' \
    --exclude='__pycache__' \
    --exclude='rendered_*' \
    --exclude='*.pyc' \
    --exclude='*.tiff' \
    --exclude='*.tif' \
    "${src}/" "${dst}/"
}

cp "${PROJECT_ROOT}/README_reproducibility.md" "${RELEASE_DIR}/README.md"
cp "${PROJECT_ROOT}/requirements.txt" "${RELEASE_DIR}/requirements.txt"
cp "${PROJECT_ROOT}/.zenodo.json" "${RELEASE_DIR}/.zenodo.json"

copy_dir "${PROJECT_ROOT}/scripts" "${RELEASE_DIR}/scripts"
copy_dir "${PROJECT_ROOT}/docs" "${RELEASE_DIR}/docs"
copy_dir "${PROJECT_ROOT}/results" "${RELEASE_DIR}/results"
copy_dir "${PROJECT_ROOT}/supplementary_tables" "${RELEASE_DIR}/supplementary_tables"
copy_dir "${PROJECT_ROOT}/figures" "${RELEASE_DIR}/figures"
copy_dir "${PROJECT_ROOT}/submission" "${RELEASE_DIR}/submission"
copy_dir "${PROJECT_ROOT}/manuscript" "${RELEASE_DIR}/manuscript"

mkdir -p "${RELEASE_DIR}/data"
copy_dir "${PROJECT_ROOT}/data/processed" "${RELEASE_DIR}/data/processed"

find "${RELEASE_DIR}" -type f | sed "s#${RELEASE_DIR}/##" | sort > "${RELEASE_DIR}/FILE_MANIFEST.txt"

rm -f "${ZIP_PATH}"
(cd "${RELEASE_ROOT}" && zip -qr "${ZIP_PATH}" "${RELEASE_NAME}")

echo "${RELEASE_DIR}"
echo "${ZIP_PATH}"
