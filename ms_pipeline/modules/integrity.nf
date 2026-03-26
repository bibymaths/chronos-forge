process INTEGRITY_CHECK {
    tag "$stage:$file.name"

    input:
    tuple val(stage), path(file), val(expected_sha256)

    output:
    path("${stage}_${file.baseName}_integrity.log")

    script:
    """
    python3 -c "
import hashlib, sys
h = hashlib.sha256()
with open('${file}', 'rb') as fh:
    for chunk in iter(lambda: fh.read(1 << 20), b''):
        h.update(chunk)
digest = h.hexdigest()
exp = '${expected_sha256}'
if exp != 'SKIP' and digest != exp:
    sys.exit(f'INTEGRITY FAIL at ${stage}: got {digest}, expected {exp}')
open('${stage}_${file.baseName}_integrity.log','w').write(f'PASS {digest}')
"
    """
}
