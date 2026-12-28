"""A Fukui-indices job (3 ORCA SPs) from the Submit tab, local or SLURM.

Moved out of tab_submit.create_tab unchanged: the tab hands over what its
widgets hold and prints into its output; this writes the job folder and
sends it.
"""

import json

from delfin.config import validate_control_text

from . import submit_form as _submit_form
from .helpers import parse_time_to_seconds


def submit_fukui_job(ctx, *, job_name, raw_input_value, control_text, time_limit_value,
                     pal_value, maxcore_value, skip_cubes_value, converts_smiles):
    """Write and send one Fukui job; True when the queue took it.

    Reads, as the tab hands them over:
      - the input geometry (SMILES or XYZ, the field the rest of the submit
        tab uses) and whether it is a SMILES (*converts_smiles*);
      - ORCA method / basis / dispersion / solvation / metal-basis from the
        CONTROL.txt text;
      - PAL, MaxCore and the time limit from the run's resource form.
    """
    time_limit_value = str(time_limit_value or '').strip() or '04:00:00'
    pal_value = int(pal_value or 0)
    maxcore_value = int(maxcore_value or 0)

    if not job_name:
        print('Error: Job name is required!')
        return False
    if not raw_input_value:
        print('Error: Paste a SMILES or XYZ block in the Input field (top of the tab).')
        return False
    if pal_value <= 0:
        print('Error: Fukui PAL must be > 0.')
        return False
    if maxcore_value <= 0:
        print('Error: Fukui MaxCore must be > 0.')
        return False
    try:
        parse_time_to_seconds(time_limit_value)
    except Exception:
        print('Error: Fukui Time Limit must use HH:MM:SS, e.g. 04:00:00.')
        return False

    # CONTROL.txt is the canonical source for charge / multiplicity /
    # functional / basis / dispersion / solvation / metal_basisset
    # — run the standard DELFIN validator before submitting so
    # the user sees the missing-key list in the dashboard instead
    # of a cryptic ORCA "INPUT ERROR" later.
    if not control_text:
        print(
            'Error: CONTROL.txt is empty. Paste a CONTROL.txt block in '
            'the field below the SMILES/XYZ input — Fukui needs charge, '
            'functional, basis, dispersion, solvation etc. set there.'
        )
        return False
    control_errors = validate_control_text(
        control_text, converts_smiles=converts_smiles,
    )
    if control_errors:
        print('Error: CONTROL.txt is missing or invalid for Fukui submission:')
        for err in control_errors:
            print(f'  • {err}')
        print(
            '\nFix the values above (e.g. replace [SOLVENT] / [METAL] '
            'placeholders with real values) and submit again.'
        )
        return False

    safe_job_name = ''.join(c for c in job_name if c.isalnum() or c in ('_', '-'))
    if not safe_job_name:
        print('Error: Job name contains only invalid characters!')
        return False

    # Imported here, as the tab does: it pulls in the SMILES engine.
    from .input_processing import clean_input_data
    cleaned_data, input_type = clean_input_data(raw_input_value)

    job_dir = ctx.calc_dir / safe_job_name
    # The tab sends Fukui here before its own check for a taken folder:
    # as every other submit path, never write over an earlier job.
    if job_dir.exists():
        print(f'Error: the job folder {safe_job_name} already exists: choose another job name.')
        return False
    try:
        job_dir.mkdir(parents=True, exist_ok=True)

        # DELFIN convention: start structure ALWAYS lives in
        # ``input.txt`` (SMILES line or XYZ block). The CLI then
        # calls ``normalize_input_file`` to produce start.txt and
        # invokes the canonical bang-line builder, exactly like
        # the classic pipeline does.
        if input_type == 'smiles':
            (job_dir / 'input.txt').write_text(cleaned_data + '\n', encoding='utf-8')
        elif input_type == 'xyz':
            (job_dir / 'input.txt').write_text(cleaned_data + '\n', encoding='utf-8')
        else:
            print(f'Error: Could not classify input as SMILES or XYZ: {input_type}')
            return False

        # Pre-OPT auto-decided: SMILES inputs need optimisation,
        # XYZ inputs are assumed to be already optimised (either
        # by the user or via the QUICK CONVERT SMILES button which
        # left an XYZ in the field).
        pre_opt_value = (input_type == 'smiles')

        # CONTROL.txt drives functional / basis / dispersion /
        # solvation / metal_basisset / RI / relativity through
        # the canonical _build_bang_line path. Persisting it in
        # job_dir matches how every other DELFIN workflow runs.
        if control_text:
            (job_dir / 'CONTROL.txt').write_text(
                _submit_form.with_resources(control_text, pal_value, maxcore_value)
                .rstrip() + '\n', encoding='utf-8')

        (job_dir / 'fukui_settings.json').write_text(
            json.dumps(
                {
                    'mode': 'fukui',
                    'input_type': input_type,
                    'pre_opt': pre_opt_value,
                    'skip_cubes': skip_cubes_value,
                    'pal': pal_value,
                    'maxcore': maxcore_value,
                    'time_limit': time_limit_value,
                },
                indent=2,
            ),
            encoding='utf-8',
        )

        # The CLI auto-detects input.txt + CONTROL.txt in the
        # job_dir, so no explicit --input is needed here.
        fukui_env = {
            'DELFIN_FUKUI_PRE_OPT': '1' if pre_opt_value else '0',
            'DELFIN_FUKUI_SKIP_CUBES': '1' if skip_cubes_value else '0',
        }

        result = ctx.backend.submit_delfin(
            job_dir=job_dir,
            job_name=safe_job_name,
            mode='fukui',
            time_limit=time_limit_value,
            pal=pal_value,
            maxcore=maxcore_value,
            extra_env=fukui_env,
        )
    except Exception as exc:
        print(f'Failed to submit Fukui job: {exc}')
        return False

    if result.returncode == 0:
        stdout = (result.stdout or '').strip()
        job_id = stdout.split()[-1] if stdout else '(unknown)'
        try:  # auto-watch (no-op unless job monitoring enabled)
            from delfin.agent.job_monitor import auto_watch_if_enabled
            auto_watch_if_enabled(job_id)
        except Exception:
            pass
        print(f'Submitted Fukui job {safe_job_name} (ID: {job_id})')
        print(f'  Input type: {input_type}')
        print(f'  Pre-OPT:    {"yes" if pre_opt_value else "no"}')
        print(f'  PAL:        {pal_value}')
        print(f'  MaxCore:    {maxcore_value}')
        print(f'  Time Limit: {time_limit_value}')
        print('')
        print('Check status in Job Status tab.')
        return True
    print(f'Submit failed: {result.stderr or result.stdout}')
    return False
