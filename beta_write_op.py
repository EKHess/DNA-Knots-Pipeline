import numpy as np
import argparse

COMPLEMENT = {
    "A": "T",
    "T": "A",
    "C": "G",
    "G": "C",
}


def read_top(top_file):
    seq = []

    with open(top_file) as f:
        next(f)  # header

        for line in f:
            fields = line.split()
            seq.append(fields[1])

    return seq


def read_dat(dat_file):
    lines = open(dat_file).read().splitlines()

    # skip:
    # t = ...
    # b = ...
    # E = ...
    nuc_lines = lines[3:]

    data = np.array(
        [[float(x) for x in line.split()]
         for line in nuc_lines]
    )

    r = data[:, 0:3]
    a1 = data[:, 3:6]
    a3 = data[:, 6:9]

    return r, a1, a3


def find_hbonds(seq, r, a1,
                dist_cutoff=0.5,
                orient_cutoff=0.95):

    # oxDNA base site
    base = r + 0.4 * a1

    hbonds = []

    N = len(seq)

    for i in range(N):

        for j in range(i + 1, N):

            if COMPLEMENT.get(seq[i]) != seq[j]:
                continue

            d = np.linalg.norm(base[i] - base[j])

            if d > dist_cutoff:
                continue

            orient = np.dot(a1[i], -a1[j])

            if orient < orient_cutoff:
                continue

            hbonds.append((i, j))

    return hbonds


def group_into_helices(pairs):

    pairs = sorted(pairs)

    helices = []
    current = [pairs[0]]

    for p in pairs[1:]:

        i0, j0 = current[-1]
        i1, j1 = p

        if i1 == i0 + 1 and j1 == j0 - 1:
            current.append(p)
        else:
            helices.append(current)
            current = [p]

    helices.append(current)

    return helices


def write_op(helices, filename="op_generated.txt"):

    with open(filename, "w") as f:

        for hnum, helix in enumerate(
                helices, start=1):

            f.write("{\n")
            f.write("order_parameter = bond\n")
            f.write(f"name = helix_{hnum}\n")

            for idx, (i, j) in enumerate(
                    reversed(helix), start=1):

                f.write(
                    f"pair{idx} = {j}, {i}\n"
                )

            f.write("}\n\n")


def parse_args():
    parser = argparse.ArgumentParser(
        description="Generate an oxDNA op.txt file from a topology and configuration."
    )

    parser.add_argument(
        "topology",
        nargs="?",
        default="kit_RBD.top",
        help="Path to oxDNA topology file (default: kit_RBD.top)"
    )

    parser.add_argument(
        "configuration",
        nargs="?",
        default="kit_RBD.dat",
        help="Path to oxDNA configuration file (default: kit_RBD.dat)"
    )

    parser.add_argument(
        "-o",
        "--output",
        default="op_generated.txt",
        help="Output op.txt filename (default: op_generated.txt)"
    )

    return parser.parse_args()


def main():

    args = parse_args()

    top_file = args.topology
    dat_file = args.configuration
    output_file = args.output

    seq = read_top(top_file)

    r, a1, a3 = read_dat(dat_file)

    hbonds = find_hbonds(seq, r, a1)

    print(f"Found {len(hbonds)} hydrogen bonds")

    helices = group_into_helices(hbonds)

    for h in helices:
        print(
            f"Helix length {len(h)} : "
            f"{h[0]} -> {h[-1]}"
        )

    write_op(helices, output_file)

    print(f"Wrote {output_file}")


if __name__ == "__main__":
    main() 
