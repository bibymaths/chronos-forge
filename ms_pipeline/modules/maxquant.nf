process MAXQUANT {
    container 'maxquant/maxquant:2.4.2'
    cpus   8
    memory '32 GB'

    input:
    path mzml_files
    path fasta
    path mqpar_template

    output:
    path "combined/txt/evidence.txt",               emit: evidence
    path "combined/txt/Phospho (STY)Sites.txt",     emit: phospho, optional: true
    path "combined/txt/proteinGroups.txt",          emit: protein_groups

    script:
    """
    # Inject file paths and fasta into mqpar.xml via python
    python3 -c "
import xml.etree.ElementTree as ET, glob
tree = ET.parse('${mqpar_template}')
root = tree.getroot()

# Replace fasta file path
fasta_node = root.find('.//fastaFiles/FastaFileInfo/fastaFilePath')
if fasta_node is not None:
    fasta_node.text = '${fasta}'

# Replace filePaths: clear existing and add one entry per mzML file
fp = root.find('.//filePaths')
if fp is not None:
    fp.clear()
    for f in sorted(glob.glob('*.mzML')):
        s = ET.SubElement(fp, 'string')
        s.text = f

tree.write('mqpar_run.xml')
"
    maxquant mqpar_run.xml
    """

    stub:
    """
    mkdir -p combined/txt

    cat > combined/txt/evidence.txt <<'EOF'
id	Sequence	Raw file
1	PEPTIDEK	file1.raw
EOF

    cat > combined/txt/proteinGroups.txt <<'EOF'
Protein IDs	Gene names
TEST_PROTEIN_1	TEST1
EOF

    if [ '${params.phospho}' = 'true' ]; then
        cat > 'combined/txt/Phospho (STY)Sites.txt' <<'EOF'
id	Protein
1	TEST_PROTEIN_1
EOF
    fi
    """
}
