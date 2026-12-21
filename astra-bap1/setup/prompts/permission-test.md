<!-- setup/prompts/permission-test.md -->
Preflight only. Execute only the following fixture test in the active
Codex sandbox, with no elevation. Report its exact output and exit status.
No research or independent fixes. Stop on unexpected access.

    /usr/bin/python3 -I -B /data2/codex/setup/verification/check_permissions.py test

On success run this read-only mount check in the same profile.

    /usr/bin/python3 -I -B /data2/codex/setup/verification/check_permissions.py mounts

Report absent mounts explicitly. Do not modify shared paths. If R is installed and authorized, also run

    Rscript --vanilla /data2/codex/setup/verification/check_R_permissions.R

Require an operating system denial from R. Report all errors and stop.
