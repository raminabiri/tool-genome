from modules.core.pipeline_stages import PIPELINE_STAGES, merge_stage_kwargs


def test_default_stages_are_annotation_amr_virulence():
    defaults = {stage.key for stage in PIPELINE_STAGES if stage.enabled_by_default}
    assert defaults == {"annotation", "amr", "virulence"}


def test_merge_stage_kwargs_combines_selected_stages_only():
    merged = merge_stage_kwargs(("annotation",))
    assert merged["execute_annotation"] is True
    assert "execute_amr" not in merged
    assert "execute_virulence" not in merged


def test_merge_stage_kwargs_empty_selection_returns_empty():
    assert merge_stage_kwargs(()) == {}


def test_merge_stage_kwargs_all_stages():
    merged = merge_stage_kwargs(tuple(stage.key for stage in PIPELINE_STAGES))
    assert merged["execute_annotation"] is True
    assert merged["execute_amr"] is True
    assert merged["execute_virulence"] is True


def test_toxin_antitoxin_stage_exists_but_not_default():
    keys = {stage.key: stage for stage in PIPELINE_STAGES}
    assert "toxin_antitoxin" in keys
    assert keys["toxin_antitoxin"].enabled_by_default is False
    assert keys["toxin_antitoxin"].kwargs["execute_toxin_antitoxin"] is True


def test_antimicrobial_peptide_stage_is_optional():
    stages = {stage.key: stage for stage in PIPELINE_STAGES}
    stage = stages["antimicrobial_peptides"]
    assert stage.enabled_by_default is False
    assert stage.kwargs["execute_antimicrobial_peptides"] is True
    assert stage.kwargs["amp_conda_env"] == "macrel_env"
