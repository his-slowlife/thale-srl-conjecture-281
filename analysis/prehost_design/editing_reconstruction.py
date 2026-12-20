#!/usr/bin/env python3
"""Independent, reference-agnostic pegRNA oriented-strand reconstruction tests.

This module models only sequence geometry. It does not model prime-editor
biology, scaffold structure, efficiency, donor haplotypes or off-targets.
"""
import hashlib


def rc(seq):
    return seq.translate(str.maketrans("ACGT", "TGCA"))[::-1]


def sha256(seq):
    return hashlib.sha256(seq.encode()).hexdigest()


def reconstruct_edited_haplotype(target, nick, pbs, rtt, min_anchor=10):
    """Reconstruct an edited haplotype without receiving the desired sequence.

    The RT template is reverse-complemented into the oriented PAM-strand
    extension. A unique longest exact terminal suffix anchors that extension
    to the target downstream of the nick. The product comprises the unchanged
    target prefix, the complete RT-derived extension and the target suffix
    after the anchor. No desired sequence or edit direction is supplied.
    """
    result = {"status": "failed", "sequence": None, "anchor_length_nt": 0,
              "anchor_oriented_start": "", "failure": ""}
    if not 0 < nick < len(target):
        result["failure"] = "nick_outside_target"
        return result
    if not 1 <= len(pbs) <= nick:
        result["failure"] = "invalid_PBS_length"
        return result
    if pbs != rc(target[nick-len(pbs):nick]):
        result["failure"] = "PBS_does_not_match_target_upstream_of_nick"
        return result
    extension = rc(rtt)
    if len(extension) < min_anchor + 1:
        result["failure"] = "RTT_too_short_for_edit_plus_terminal_anchor"
        return result

    # Search the full local target rather than assuming an insertion/deletion
    # offset. The longest anchor is preferred; ties must resolve to one product.
    candidates_by_length = {}
    for anchor_len in range(min_anchor, len(extension) + 1):
        anchor = extension[-anchor_len:]
        start = 0
        hits = []
        while True:
            pos = target.find(anchor, start)
            if pos < 0:
                break
            if pos >= nick:
                product = target[:nick] + extension + target[pos+anchor_len:]
                hits.append((pos, product))
            start = pos + 1
        if hits:
            candidates_by_length[anchor_len] = hits
    if not candidates_by_length:
        result["failure"] = "no_terminal_RTT_homology_anchor"
        return result
    anchor_len = max(candidates_by_length)
    hits = candidates_by_length[anchor_len]
    products = {product for _, product in hits}
    if len(products) != 1:
        result["failure"] = "ambiguous_longest_terminal_homology_anchor"
        return result
    # If several positions give the identical product, retain coordinates as a
    # semicolon-separated audit field rather than choosing one silently.
    positions = sorted({pos for pos, _ in hits})
    result.update({"status": "reconstructed", "sequence": hits[0][1],
                   "anchor_length_nt": anchor_len,
                   "anchor_oriented_start": ";".join(map(str, positions)),
                   "failure": ""})
    return result


def run_self_tests():
    """Synthetic insertion/deletion, both strands, and negative controls."""
    target = ("ACGTTGCAAGTCCTAGGATCCGATGCTACGTAGGCTAACCGTTAGGCATCGATG"
              "TCCGATAGCTAGGCTAACGATCGTAGCTAGCATCGATGGCATTCGAGGATCCGAT"
              "CGTACCTGACTGATCGTAGCTAGCTTACGGATCCTAGCTAGCATCGTA")
    deleted_pos = 65
    deletion = target[:deleted_pos] + target[deleted_pos+1:]
    for strand in ("plus", "minus"):
        oriented_target = target if strand == "plus" else rc(target)
        desired = deletion if strand == "plus" else rc(deletion)
        edit_index = deleted_pos if strand == "plus" else len(target) - 1 - deleted_pos
        nick = edit_index - 20
        pbs = rc(oriented_target[nick-12:nick])
        extension = desired[nick:nick+50]
        rtt = rc(extension)
        reconstructed = reconstruct_edited_haplotype(oriented_target, nick, pbs, rtt)
        assert reconstructed["status"] == "reconstructed", reconstructed
        assert reconstructed["sequence"] == desired
        assert len(reconstructed["sequence"]) == len(oriented_target) - 1

        wrong_extension = ("A" if extension[5] != "A" else "C") + extension[6:]
        wrong_extension = extension[:5] + wrong_extension
        wrong = reconstruct_edited_haplotype(oriented_target, nick, pbs, rc(wrong_extension))
        assert wrong["status"] == "reconstructed"
        assert wrong["sequence"] != desired
        bad_pbs = reconstruct_edited_haplotype(oriented_target, nick, "A" * 12, rtt)
        assert bad_pbs["status"] == "failed"
        truncated = reconstruct_edited_haplotype(oriented_target, nick, pbs, rc(desired[nick:nick+12]))
        assert truncated["status"] == "reconstructed"
        assert truncated["sequence"] != desired

    insertion_target = deletion
    insertion_desired = target
    for strand in ("plus", "minus"):
        oriented_target = insertion_target if strand == "plus" else rc(insertion_target)
        desired = insertion_desired if strand == "plus" else rc(insertion_desired)
        # Insertion is an inter-base edit on the target. After reverse
        # complementing, the desired inserted base is at N_desired-1-plus_pos.
        insertion_index = deleted_pos if strand == "plus" else len(desired) - 1 - deleted_pos
        nick = insertion_index - 20
        pbs = rc(oriented_target[nick-12:nick])
        rtt = rc(desired[nick:nick+50])
        reconstructed = reconstruct_edited_haplotype(oriented_target, nick, pbs, rtt)
        assert reconstructed["status"] == "reconstructed", reconstructed
        assert reconstructed["sequence"] == desired
        assert len(reconstructed["sequence"]) == len(oriented_target) + 1
    return {"deletion_both_orientations": "passed", "insertion_both_orientations": "passed",
            "wrong_RTT_negative_control": "passed", "wrong_PBS_negative_control": "passed",
            "truncated_RTT_negative_control": "passed"}
