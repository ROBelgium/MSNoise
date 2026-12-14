import matplotlib
matplotlib.use("Agg")
import matplotlib as mpl
import pytest
from click.testing import CliRunner


def test_themes_set_and_restore():
    from msnoise.plots import set_theme, use_theme
    from msnoise.plots.theme import ink, paper
    set_theme("matplotlib")
    default_fg = mpl.rcParams["text.color"]
    with use_theme("dark"):
        assert mpl.rcParams["axes.facecolor"] == "#131A22"
        assert ink() == "#D3D9E0" and paper() == "#131A22"
        assert mpl.rcParams["axes.prop_cycle"].by_key()["color"][0] == "#7CC4E0"
    assert mpl.rcParams["text.color"] == default_fg
    set_theme("paper")
    assert mpl.rcParams["savefig.dpi"] == 300 and mpl.rcParams["pdf.fonttype"] == 42
    set_theme("light")          # starts from the defaults: no paper fonts left
    assert mpl.rcParams["font.size"] == mpl.rcParamsDefault["font.size"]
    set_theme("matplotlib")
    assert mpl.rcParams["axes.facecolor"] == mpl.rcParamsDefault["axes.facecolor"]
    with pytest.raises(ValueError):
        set_theme("neon")


def test_dark_figure_draws(tmp_path):
    import matplotlib.pyplot as plt
    from msnoise.plots import use_theme
    from msnoise.plots.theme import ink
    with use_theme("dark"):
        fig, ax = plt.subplots()
        ax.plot([0, 1], [0, 1])
        ax.axhline(0, c=ink())
        fig.savefig(tmp_path / "d.png")
        plt.close(fig)
    assert (tmp_path / "d.png").stat().st_size > 0


def test_cli_theme_option(monkeypatch):
    import msnoise.plots.theme as T
    from msnoise.scripts.msnoise import cli
    assert "--theme" in CliRunner().invoke(cli, ["--help"]).output
    called = []
    monkeypatch.setattr(T, "set_theme", lambda n: called.append(n))
    r = CliRunner().invoke(cli, ["--theme", "dark", "plot", "--help"], obj={})
    assert r.exit_code == 0 and called == ["dark"]
    r = CliRunner().invoke(cli, ["plot", "--help"], obj={},
                           env={"MSNOISE_THEME": "paper"})
    assert called == ["dark", "paper"]
    assert CliRunner().invoke(cli, ["--theme", "neon", "plot", "--help"]).exit_code != 0


def test_msnoise_theme(tmp_path):
    import matplotlib.pyplot as plt
    from msnoise.plots import set_theme, use_theme
    from msnoise.plots.theme import NAVY, ORANGE, TEAL, subtitle
    with use_theme("msnoise"):
        assert mpl.rcParams["axes.prop_cycle"].by_key()["color"][:3] == [NAVY, ORANGE, TEAL]
        assert mpl.rcParams["axes.titlelocation"] == "left"
        assert mpl.rcParams["xaxis.labellocation"] == "right"
        assert "msnoise" in mpl.colormaps and "msnoise_div_r" in mpl.colormaps
        fig, ax = plt.subplots()
        ax.plot([0, 1], [0, 1])
        subtitle(ax, "a muted line", title="Title")
        assert ax.get_title("left") == "Title"
        assert any(t.get_text() == "a muted line" for t in ax.texts)
        ax.imshow([[0, 1], [1, 0]], cmap="msnoise_div")
        fig.savefig(tmp_path / "m.png")
        plt.close(fig)
    set_theme("msnoise")
    set_theme("msnoise")                  # colour maps registered once, no error
    for name in ("msnoise_bright", "msnoise_dark", "msnoise_bright_dark"):
        set_theme(name)
        assert mpl.rcParams["axes.grid"] and mpl.rcParams["axes.axisbelow"]
        assert mpl.rcParams["image.cmap"] in mpl.colormaps
    assert mpl.rcParams["axes.facecolor"] == "#131A22"     # bright dark
    from msnoise.plots.theme import tok
    assert tok("div") == "msnoise_bright_div_dark" and tok("div") in mpl.colormaps
    set_theme("matplotlib")
