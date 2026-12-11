#!/usr/bin/env python3
"""Sinh .github/workflows/vong13-V.yml (4 chang noi nhau qua diem kiem --ckpt/--resume)."""
NCH = 6
head = '''name: Vong 13-V SENT 3D (hex) va doi chung 2D

# Vong 13-V (11/12/2026): ban 3D cua SENT khe hinh hoc (code/benchmark_A3D.py) va ca 2D doi chung
# (code/benchmark_A.py).  Ghi truoc: ket-qua/2026-12-11-vong13-V/GHI-TRUOC.md.
# Tep nay SINH bang ket-qua/2026-12-11-vong13-V/sinh_workflow.py; %d chang, noi bang diem kiem.

on:
  workflow_dispatch:
    inputs:
      ds:
        description: "Tep danh sach ca"
        required: false
        default: ".github/vong13-V.json"

permissions:
  contents: write

jobs:
  doc-ca:
    runs-on: ubuntu-latest
    outputs:
      ca: ${{ steps.c.outputs.ca }}
    steps:
      - uses: actions/checkout@v4
      - id: c
        run: echo "ca=$(python3 -c 'import json;print(json.dumps(json.load(open("${{ inputs.ds || '.github/vong13-V.json' }}"))))')" >> "$GITHUB_OUTPUT"
''' % NCH

job = '''
  c{n}:
    needs: {needs}
    runs-on: ubuntu-latest
    container: dolfinx/dolfinx@sha256:2ae4bfbc0d9077268880faf04c72750528bee986c94ab223a2c159969bd56fa8
    timeout-minutes: 355
    strategy:
      fail-fast: false
      matrix:
        include: ${{{{ fromJSON(needs.doc-ca.outputs.ca) }}}}
    defaults:
      run:
        shell: bash
    env:
      CHANG: "{n}"
    steps:
      - name: Cai git
        run: (command -v git || (apt-get update -qq && apt-get install -y -qq git)) >/dev/null
      - uses: actions/checkout@v4
      - name: Lay diem kiem chang truoc
        if: env.CHANG != '1'
        uses: actions/download-artifact@v4
        continue-on-error: true
        with:
          name: ck13v-${{{{ matrix.tag }}}}
          path: truoc
      - name: Chay
        working-directory: code
        run: |
          set +e
          R=$GITHUB_WORKSPACE/ket-qua/2026-12-11-vong13-V/chay; mkdir -p $R
          tag=${{{{ matrix.tag }}}}; ck=ck_$tag; f=A_$tag.log
          [ -f ../truoc/$f ] && cp ../truoc/$f . ; [ -d ../truoc/$ck ] && cp -r ../truoc/$ck .
          touch $f
          if grep -q "PEAK LOAD" $f; then echo "da xong"; exit 0; fi
          [ "$CHANG" != 1 ] && [ ! -d $ck ] && {{ echo "khong co diem kiem chang truoc"; exit 0; }}
          rs=""; ls $ck/r0of${{{{ matrix.nhan }}}}_s*.npz >/dev/null 2>&1 && rs="--resume"
          echo "=== CHANG $CHANG $(date -u +%FT%TZ) ${{rs:-tu dau}} ${{{{ matrix.script }}}} ${{{{ matrix.nhan }}}} nhan (GitHub Actions)" >> $f
          echo "=== MAY: $(nproc) nhan; $(grep -m1 "model name" /proc/cpuinfo | cut -d: -f2)" >> $f
          python3 -c "import dolfinx, petsc4py; print('=== DOLFINx', dolfinx.__version__, 'PETSc', petsc4py.PETSc.Sys.getVersion())" >> $f 2>&1
          echo "=== ARGS: ${{{{ matrix.args }}}}" >> $f
          t0=$(date +%s)
          timeout 335m mpirun -n ${{{{ matrix.nhan }}}} python3 -u ${{{{ matrix.script }}}} ${{{{ matrix.args }}}} --ckpt $ck $rs --out $tag >> $f 2>&1
          echo "=== EXIT=$? $(date -u +%FT%TZ) thoi gian chang $(( $(date +%s) - t0 )) s" >> $f
          tail -4 $f
          cp -f $f $R/
          mkdir -p ../ckout; cp -f $f ../ckout/; [ -d $ck ] && cp -r $ck ../ckout/
          if grep -q "PEAK LOAD" $f; then
            python3 -c "import h5py" 2>/dev/null || pip install -q h5py || pip install -q --break-system-packages h5py || true
            [ -s loaddisp_$tag.txt ] && cp -f loaddisp_$tag.txt $R/
            mkdir -p ../out
            for suf in "" _z0 _zt; do
              b=damage_AT2_ell0.01$suf
              if [ -s $b.h5 ]; then
                python3 measure_kink.py $b.xdmf --ell 0.01 --dmin 0.2 --x0 0.60 --ve > $R/goc_${{tag}}$suf.txt 2>&1
                cp -f $b.h5 $b.xdmf ../out/ 2>/dev/null; mv ../out/$b.h5 ../out/${{tag}}$suf.h5; mv ../out/$b.xdmf ../out/${{tag}}$suf.xdmf
              fi
            done
          fi
      - name: Luu diem kiem
        if: always()
        uses: actions/upload-artifact@v4
        with:
          name: ck13v-${{{{ matrix.tag }}}}
          path: ckout/
          retention-days: 7
          overwrite: true
          if-no-files-found: ignore
      - name: Luu truong
        if: always()
        uses: actions/upload-artifact@v4
        with:
          name: truong-13V-${{{{ matrix.tag }}}}
          path: out/
          retention-days: 30
          overwrite: true
          if-no-files-found: ignore
      - name: Commit
        if: always()
        run: |
          git config --global --add safe.directory "$GITHUB_WORKSPACE"
          git config user.name "github-actions[bot]"
          git config user.email "github-actions[bot]@users.noreply.github.com"
          git add ket-qua/2026-12-11-vong13-V/chay || exit 0
          git commit -qm "Actions: vong 13-V ${{{{ matrix.tag }}}} chang {n} (run ${{{{ github.run_id }}}})" || exit 0
          for i in 1 2 3 4 5 6; do (git pull -q --rebase -X theirs || git rebase --abort) && git push -q && break; sleep $((5*i)); done
'''
out = head
for n in range(1, NCH + 1):
    needs = "doc-ca" if n == 1 else f"[doc-ca, c{n-1}]"
    out += job.format(n=n, needs=needs)
    if n > 1:
        out = out.replace(f"  c{n}:\n    needs: {needs}\n", f"  c{n}:\n    needs: {needs}\n    if: ${{{{ !cancelled() }}}}\n")
open(".github/workflows/vong13-V.yml", "w").write(out)
