#!/usr/bin/env python3
"""Read an operator-provided private file when OpenSSH requests a password."""
import os
import sys
from pathlib import Path

if len(sys.argv)!=2 or 'password' not in sys.argv[1].lower():
    sys.exit(1)
sys.stdout.buffer.write(Path(os.environ['MBS_SSH_PASSWORD_FILE']).read_bytes().rstrip(b'\r\n')+b'\n')
