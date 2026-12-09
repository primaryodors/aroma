from Bio import Phylo
from io import StringIO

tree = Phylo.read("../tmp/tmp.tre", "nexus")
outgroup_name = "VN1R5"
outgroup_clade = tree.find_clades(outgroup_name)

try:
    outgroup = next(outgroup_clade)
    tree.root_with_outgroup(outgroup)
    print(f"Tree successfully rerooted with {outgroup_name} as the outgroup.")

except StopIteration:
    print(f"Error: Outgroup '{outgroup_name}' not found in the tree.")

Phylo.write(tree, "../tmp/rooted.tre", "nexus")