from fdgrapher.vrt import add_decades, annotate_vrt, count_frequencies, iter_units, write_training_texts

SUBCORPORA = {"party": ["CDU", "SPD"], "decade": ["1990", "2000"]}

# word, pos, lemma; speeches delimited by party/year regions as in GermaParl
VRT = """<?xml version="1.0" encoding="ISO-8859-1" standalone="yes" ?>
<corpus GERMAPARL>
<party CDU>
<year 1998>
Die\tART\tdie
Arbeit\tNN\tArbeit
ist\tVAFIN\tsein
gut\tADJD\tgut
</year>
</party>
<party CSU>
<year 2003>
Der\tART\tdie
Lohn\tNN\tLohn
ist\tVAFIN\tsein
hoch\tADJD\thoch
</year>
</party>
<party >
<year 2004>
(\t$(\t(
Beifall\tNN\tBeifall
bei\tAPPR\tbei
)\t$(\t)
</year>
</party>
<party SPD>
<year 2005>
Arbeit\tNN\tArbeit
</year>
</party>
<party fraktionslos>
<year 2006>
Die\tART\tdie
Arbeit\tNN\tArbeit
ist\tVAFIN\tsein
schwer\tADJD\tschwer
</year>
</party>
</corpus>
"""


def write_vrt(tmp_path, text=VRT, encoding="utf-8"):
    path = tmp_path / "corpus.vrt"
    path.write_text(text, encoding=encoding)
    return path


def test_add_decades_wraps_years_and_reencodes(tmp_path):
    src = write_vrt(tmp_path, VRT.replace("Lohn\tNN", "Löhne\tNN"), encoding="latin1")
    out = tmp_path / "decades.vrt"
    add_decades(src, out, in_encoding="latin1")
    lines = out.read_text(encoding="utf-8").splitlines()

    assert lines[0] == '<?xml version="1.0" encoding="UTF-8" standalone="yes" ?>'
    assert lines[3:5] == ["<decade 1990>", "<year 1998>"]
    assert lines[lines.index("</year>") + 1] == "</decade>"
    assert lines.count("<decade 2000>") == 4
    assert "Löhne\tNN\tLohn" in lines


def test_iter_units_skips_short_and_parenthesized_units(tmp_path):
    path = tmp_path / "decades.vrt"
    add_decades(write_vrt(tmp_path), path)
    units = list(iter_units(path, ["party", "decade"], column=3, replace_meta={"CSU": "CDU"}))

    assert [meta for meta, _ in units] == [
        {"party": "CDU", "decade": "1990"},
        {"party": "CDU", "decade": "2000"},
        {"party": "fraktionslos", "decade": "2000"},
    ]
    assert units[1][1] == ["die", "Lohn", "sein", "hoch"]


def test_count_frequencies(tmp_path):
    path = tmp_path / "decades.vrt"
    add_decades(write_vrt(tmp_path), path)
    freqs = count_frequencies(path, SUBCORPORA, column=3, replace_meta={"CSU": "CDU"})

    assert freqs["all"]["Arbeit"] == 2
    assert freqs["CDU"]["sein"] == 2
    assert freqs["2000"]["Arbeit"] == 1
    assert "SPD" not in freqs  # its only speech is too short


def test_training_texts_contain_only_their_subcorpus(tmp_path):
    path = tmp_path / "decades.vrt"
    add_decades(write_vrt(tmp_path), path)
    paths = write_training_texts(
        path, tmp_path / "model", SUBCORPORA, column=3, min_count=1, replace_meta={"CSU": "CDU"}
    )

    assert paths["1990"].read_text().splitlines() == ["die Arbeit sein gut"]
    assert paths["CDU"].read_text().splitlines() == ["die Arbeit sein gut", "die Lohn sein hoch"]
    assert paths["SPD"].read_text() == ""
    assert len(paths["compass"].read_text().splitlines()) == 3


def test_training_texts_apply_min_count_per_subcorpus(tmp_path):
    path = tmp_path / "decades.vrt"
    add_decades(write_vrt(tmp_path), path)
    paths = write_training_texts(
        path, tmp_path / "model", SUBCORPORA, column=3, min_count=2, replace_meta={"CSU": "CDU"}
    )

    assert paths["CDU"].read_text().splitlines() == ["die sein", "die sein"]
    assert paths["compass"].read_text().splitlines()[0] == "die Arbeit sein"


def test_annotate_vrt_always_writes_one_column_per_attribute(tmp_path):
    path = tmp_path / "decades.vrt"
    add_decades(write_vrt(tmp_path), path)
    out = tmp_path / "clusters.vrt"
    labels = {
        "CDU": {"Arbeit": "CDU_Arbeit", "Lohn": "CDU_Lohn"},
        "SPD": {"Arbeit": "SPD_Arbeit"},
        "1990": {"Arbeit": "90_Arbeit"},
        "2000": {"Arbeit": "00_Arbeit", "Lohn": "00_Lohn"},
    }
    counts = annotate_vrt(
        path, out, labels, SUBCORPORA, column=3, ignore_meta={""}, replace_meta={"CSU": "CDU"}
    )
    tokens = [line.split("\t") for line in out.read_text().splitlines() if not line.startswith("<")]

    assert all(len(t) == 3 for t in tokens)
    assert ["Arbeit", "CDU_Arbeit", "90_Arbeit"] in tokens
    assert ["Lohn", "CDU_Lohn", "00_Lohn"] in tokens  # CSU treated as CDU
    assert ["Arbeit", "SPD_Arbeit", "00_Arbeit"] in tokens
    assert ["Arbeit", "-", "00_Arbeit"] in tokens  # fraktionslos has no model
    assert counts == {"party": 3, "decade": 4}


def test_annotate_vrt_keep_layers(tmp_path):
    path = write_vrt(tmp_path)
    out = tmp_path / "clusters.vrt"
    annotate_vrt(path, out, {"CDU": {"gut": "CDU_gut"}}, {"party": ["CDU"]}, column=3, keep_layers=True)

    assert "gut\tADJD\tgut\tCDU_gut" in out.read_text().splitlines()


def test_xml_entities_are_decoded_and_labels_escaped(tmp_path):
    vrt = "<party CDU>\n<year 1998>\nPeter&apos;s\tNE\tPeter&apos;s\nA&amp;O\tNE\tA&amp;O\nist\tV\tist\ngut\tA\tgut\n</year>\n</party>\n"
    path = write_vrt(tmp_path, vrt)
    units = list(iter_units(path, ["party"], column=3))
    assert units[0][1][:2] == ["Peter's", "A&O"]

    out = tmp_path / "clusters.vrt"
    labels = {"CDU": {"Peter's": "CDU_Peter's|A&O", "A&O": "CDU_Peter's|A&O"}}
    annotate_vrt(path, out, labels, {"party": ["CDU"]}, column=3)
    lines = out.read_text().splitlines()
    assert "Peter&apos;s\tCDU_Peter's|A&amp;O" in lines
    assert "A&amp;O\tCDU_Peter's|A&amp;O" in lines
