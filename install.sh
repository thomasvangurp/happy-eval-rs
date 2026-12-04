#!/bin/sh
set -eu

REPO="${HAPPY_EVAL_REPO:-thomasvangurp/happy-eval-rs}"
VERSION="${HAPPY_EVAL_VERSION:-latest}"
INSTALL_DIR="${HAPPY_EVAL_INSTALL_DIR:-$HOME/.local/bin}"

OS="$(uname -s)"
ARCH="$(uname -m)"

case "$OS" in
  Linux)
    case "$ARCH" in
      x86_64|amd64) ARCHIVE="happy-eval-linux-x86_64.tar.gz" ;;
      aarch64|arm64) ARCHIVE="happy-eval-linux-aarch64.tar.gz" ;;
      *) echo "Unsupported Linux architecture: $ARCH" >&2; exit 1 ;;
    esac
    ;;
  Darwin)
    case "$ARCH" in
      arm64|aarch64) ARCHIVE="happy-eval-macos-aarch64.tar.gz" ;;
      x86_64) ARCHIVE="happy-eval-macos-x86_64.tar.gz" ;;
      *) echo "Unsupported macOS architecture: $ARCH" >&2; exit 1 ;;
    esac
    ;;
  *)
    echo "Unsupported OS: $OS (install from source via: cargo install happy-eval)" >&2
    exit 1
    ;;
esac

if [ "$VERSION" = "latest" ]; then
  BASE_URL="https://github.com/${REPO}/releases/latest/download"
else
  BASE_URL="https://github.com/${REPO}/releases/download/${VERSION}"
fi

TMP_DIR="$(mktemp -d)"
trap 'rm -rf "$TMP_DIR"' EXIT

echo "Downloading ${ARCHIVE} from ${BASE_URL}..."
curl -fLsS "${BASE_URL}/${ARCHIVE}" -o "${TMP_DIR}/${ARCHIVE}"
curl -fLsS "${BASE_URL}/SHA256SUMS" -o "${TMP_DIR}/SHA256SUMS"

echo "Verifying SHA-256 checksum..."
(
  cd "$TMP_DIR"
  grep "  ${ARCHIVE}\$" SHA256SUMS > expected.sha256
  if command -v sha256sum >/dev/null 2>&1; then
    sha256sum -c expected.sha256
  elif command -v shasum >/dev/null 2>&1; then
    shasum -a 256 -c expected.sha256
  else
    echo "Warning: neither sha256sum nor shasum found; skipping checksum verification" >&2
  fi
)

tar -xzf "${TMP_DIR}/${ARCHIVE}" -C "$TMP_DIR"
mkdir -p "$INSTALL_DIR"
install -m 0755 "${TMP_DIR}/happy-eval" "${INSTALL_DIR}/happy-eval"

echo "Installed happy-eval to ${INSTALL_DIR}/happy-eval"
case ":${PATH}:" in
  *":${INSTALL_DIR}:"*) ;;
  *) echo "Add ${INSTALL_DIR} to your PATH: export PATH=\"${INSTALL_DIR}:\$PATH\"" ;;
esac
"${INSTALL_DIR}/happy-eval" --version
