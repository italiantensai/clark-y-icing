ICING_ROOT="$(CDPATH= cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)"
export PATH="$ICING_ROOT/.venv/bin:$ICING_ROOT/.tools/su2/bin:$PATH"
export LD_LIBRARY_PATH="$ICING_ROOT/.tools/libs/usr/lib/x86_64-linux-gnu${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}"
