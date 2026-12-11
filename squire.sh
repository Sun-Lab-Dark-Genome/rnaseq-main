#!/bin/bash
set -euo pipefail

# prepend the path to enable the version specific binaries
# for SQuIRE dependencies
export PATH="/opt/squire/bin:$PATH"

squire "$@"
