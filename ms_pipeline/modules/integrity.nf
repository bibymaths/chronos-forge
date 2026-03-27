process INTEGRITY_CHECK {
    tag "$stage:$file.name"

    input:
    tuple val(stage), path(file), val(expected_sha256)

    output:
    path("${stage}_${file.baseName}_integrity.log")

    script:
    """
    set -euo pipefail

    digest=\$(sha256sum '${file}' | awk '{print \$1}')
    exp='${expected_sha256}'

    if [ "\$exp" != "SKIP" ] && [ "\$digest" != "\$exp" ]; then
        echo "INTEGRITY FAIL at ${stage}: got \$digest, expected \$exp" >&2
        exit 1
    fi

    echo "PASS \$digest" > '${stage}_${file.baseName}_integrity.log'
    """
}
