process MSCONVERT {
    container 'quay.io/biocontainers/proteowizard:3.0.19302--hdfd78af_0'

    input:
    path raw_file

    output:
    path "*.mzML"

    script:
    """
    msconvert ${raw_file} --mzML --filter "peakPicking true 1-" \
        --filter "zeroSamples removeExtra" -o .
    """
    
    stub:
    """
    echo 'SYNTHETIC_MZML_STUB' > "${raw_file.baseName}.mzML"
    """
}
