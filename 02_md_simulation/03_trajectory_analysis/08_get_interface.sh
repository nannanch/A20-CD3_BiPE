#!/bin/bash
# =============================================================================
# 07_get_interface.sh
# -----------------------------------------------------------------------------
# Purpose : Turn the residue-pair list from 06_interface10A.in into compact
#           cpptraj selection masks. Unique residues are extracted from the
#           two columns of interface_summary.dat, split into the BiPE side and
#           the antigen side using the boundaries below, and consecutive
#           numbers are collapsed into ranges. The combined mask is the one
#           used to truncate the complex for the NMODE entropy calculation.
# Run     : ./07_get_interface.sh
# Input   : interface_summary.dat  (from 06_interface10A.in)
# Output  : interface_report.txt   (residue counts and masks; also printed)
# Note    : Edit bite_min/bite_max and cd3ep_min/cd3ep_max to match the system
#           analyzed, using the same boundaries as in 06_interface10A.in.
# =============================================================================
if [ ! -f interface_summary.dat ]; then
    echo "Error: interface_summary.dat not found."
    exit 1
fi

# Extract unique residues from columns 1 and 2
all_res=$(awk 'NR > 1 {print $1; print $2}' interface_summary.dat | sort -nu)

# Python block to handle range collapsing, counting, and file export
python3 - <<EOF


# Define boundaries based on your CPPTRAJ input
bite_min, bite_max = 1, 290
cd3ep_min, cd3ep_max = 291, 380

res_list = [int(line.strip()) for line in """$all_res""".splitlines() if line.strip()]

def get_ranges(numbers):
    if not numbers:
        return ""
    ranges = []
    start = numbers[0]
    for i in range(1, len(numbers)):
        if numbers[i] != numbers[i-1] + 1:
            ranges.append(f"{start}-{numbers[i-1]}" if start != numbers[i-1] else str(start))
            start = numbers[i]
    ranges.append(f"{start}-{numbers[-1]}" if start != numbers[-1] else str(start))
    return ",".join(ranges)

bite_res = [r for r in res_list if bite_min <= r <= bite_max]
cd3ep_res = [r for r in res_list if cd3ep_min <= r <= cd3ep_max]

bite_mask = get_ranges(bite_res)
cd3ep_mask = get_ranges(cd3ep_res)
combined_mask = get_ranges(sorted(res_list))

# Prepare the report content
report = []
report.append("--- Interface Analysis Report ---")
report.append(f"BiTE Interface Count: {len(bite_res)} residues")
report.append(f"BiTE Range: :{bite_mask}\n")
report.append(f"cd3ep Interface Count: {len(cd3ep_res)} residues")
report.append(f"cd3ep Range: :{cd3ep_mask}\n")
report.append("Full Selection Mask (for NMODE/Entropy):")
report.append(f":{combined_mask}")

# Print to terminal
for line in report:
    print(line)

# Export to text file
with open('interface_report.txt', 'w') as f:
    f.write("\n".join(report))

print("\nReport saved to: interface_report.txt")
EOF
