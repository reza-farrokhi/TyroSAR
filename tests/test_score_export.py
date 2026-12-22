import json
from pathlib import Path
import pytest
from streamlit.testing.v1 import AppTest
from tyrosar.project_store import ProjectStore

ROOT = Path(__file__).resolve().parents[1]

@pytest.mark.skipif(not (ROOT/"results/qsar_v1/models.json").exists() or
                    not (ROOT/"results/article2_models/catalog.json").exists(),
                    reason="Private reference models required")
def test_domain_export_matches_display(tmp_path):
    project = ProjectStore.create(tmp_path, "ارزیابی")
    app = AppTest.from_file(str(ROOT/"app.py"), default_timeout=60)
    app.query_params["workspace"] = "models"
    app.query_params["project"] = str(project.root)
    app.run()
    for model in ["SVR", "M02"]:
        app.selectbox(key="qsar_choice").set_value(model).run()
        app.button(key="score_qsar").click().run()
        assert not app.exception and not app.error
        run = project.read()["runs"][-1]
        saved = json.loads((project.output_directory(run["run_id"])/"prediction.json").read_text())
        note = saved["interpretation"]
        assert saved["model"] == model
        assert any(note["status_fa"] in item.value for item in app.markdown)
        assert any(note["limitation_fa"] in item.value for item in app.caption)
        assert saved["supported"] == (note["structural_domain"] == "inside")
        assert note["similarity_margin"] == saved["max_tanimoto"] - saved["threshold"]

