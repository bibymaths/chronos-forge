process MZQC_CHECK {
    container 'python:3.11'

    input:
    path mzml_file

    output:
    path "${mzml_file.baseName}.mzqc"

    script:
    """
    pip install --target /tmp/mzqc_deps qccalculator pymzqc -q
    PYTHONPATH=/tmp/mzqc_deps python3 "${projectDir}/bin/mzqc_check.py" \
        "${mzml_file}" "${mzml_file.baseName}.mzqc" \
        --min_ms2 ${params.qc_min_ms2} --min_tic ${params.qc_min_tic}
    """
    
    stub:
    """
    cat > "${mzml_file.baseName}.mzqc" <<'EOF'
    {"stub":true,"status":"not_scientific_qc"}
    EOF
    """
}
