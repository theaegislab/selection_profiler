from selection.genetics import (CHANNEL_INDEX, CHANNELS, CODON_TABLE, channel, revcomp,
                                snv_class, translate)


def test_revcomp_and_translate():
    assert revcomp("AACGTN") == "NACGTT"
    assert translate("ATGAAATGGTAA") == "MKW*"
    assert sorted(c for c, a in CODON_TABLE.items() if a == "*") == ["TAA", "TAG", "TGA"]
    assert len(CODON_TABLE) == 64


def test_96_channels():
    assert len(CHANNELS) == 96 == len(set(CHANNELS))
    assert all(c[1] in "CT" for c in CHANNELS)


def test_channel_is_strand_symmetric():
    # C>T in ACG on the forward strand is the same event as G>A in CGT
    assert channel("ACG", "T") == CHANNEL_INDEX["ACG>T"]
    assert channel("CGT", "A") == CHANNEL_INDEX["ACG>T"]
    assert channel("cat", "C") == CHANNEL_INDEX["ATG>G"]   # A>C reported as T>G, lower case ok


def test_channel_rejects_bad_input():
    assert channel("ANG", "T") is None   # N in context
    assert channel("ACG", "C") is None   # not a change


def test_snv_class():
    assert snv_class("TGG", 2, "A") == "nonsense"      # W -> *
    assert snv_class("CTT", 2, "C") == "synonymous"    # L -> L
    assert snv_class("ATG", 0, "C") == "missense"      # M -> L
    assert snv_class("TAA", 2, "G") == "synonymous"    # * -> *
    assert snv_class("TAA", 0, "C") == "stop_lost"     # * -> Q
