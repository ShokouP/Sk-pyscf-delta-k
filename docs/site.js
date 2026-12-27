(() => {
  "use strict";

  const byId = id => document.getElementById(id);
  const chinese = document.documentElement.lang.startsWith("zh");
  const t = (en, zh) => chinese ? zh : en;
  const put = (id, text) => { byId(id).textContent = text; };
  const canonical = document.querySelector('link[rel="canonical"]').href;

  function showCopyButton(button, getText) {
    if (!navigator.clipboard?.writeText) return;
    button.hidden = false;
    button.addEventListener("click", async () => {
      const text = getText();
      const isLink = button.dataset.copy === "link";
      try {
        await navigator.clipboard.writeText(text);
        notify(isLink ? t("Case link copied", "已复制算例链接") : t("Commands copied", "已复制命令"));
      } catch {
        if (isLink) {
          window.prompt(t("Copy the link manually", "请手动复制链接"), text);
        } else {
          const range = document.createRange();
          range.selectNodeContents(byId(button.dataset.copy));
          const selection = window.getSelection();
          selection.removeAllRanges();
          selection.addRange(range);
          notify(t("Commands selected. Copy them manually.", "命令已选中，请手动复制。"));
        }
      }
    });
  }

  let toastTimer;
  function notify(message) {
    clearTimeout(toastTimer);
    put("toast", message);
    toastTimer = setTimeout(() => put("toast", ""), 2800);
  }

  for (const button of document.querySelectorAll(".terminal button[data-copy]")) {
    showCopyButton(button, () => byId(button.dataset.copy).textContent);
  }

  // The static caffeine result and the installation commands also work offline.
  if (typeof measured === "undefined" || !Array.isArray(measured) || !measured.length) return;

  const picker = byId("case");
  const localeLink = byId("language");
  const localePath = localeLink.getAttribute("href");
  const caseLinks = document.querySelectorAll("a[data-case]");
  const byKey = new Map(measured.map(row => [row.id, row]));
  const initial = byKey.get("core-4") || measured[0];
  const backend = {
    df: "DF-JK",
    incore: t("Four-center, in-core", "四中心 · 内存"),
    direct: t("Four-center, direct", "四中心 · 直接计算")
  };
  const trial = {
    "functionals-3": t("Trial grid 0, up to 2 corrections", "试算网格 0，最多校正 2 次"),
    "m06grid-1": t("Trial grid 1, up to 2 corrections", "试算网格 1，最多校正 2 次"),
    "m06more-1": t("Trial grid 0, up to 5 corrections", "试算网格 0，最多校正 5 次")
  };
  const name = row => row.name[chinese ? 1 : 0];
  const suffix = id => "?case=" + encodeURIComponent(id) + "#benchmarks";
  const readKey = () => new URLSearchParams(location.search).get("case");

  for (const row of measured) {
    const labels = [name(row), row.xc, row.basis, backend[row.backend], trial[row.id]];
    picker.add(new Option(labels.filter(Boolean).join(" · "), row.id));
  }

  function updateDetails(row) {
    const single = row.repeat === 1;
    const parameters = [row.xc, row.basis, row.aos + " AO", backend[row.backend],
      t("Grid ", "网格 ") + row.level, trial[row.id]];
    put("molecule-name", name(row));
    put("spec", parameters.filter(Boolean).join(" · "));
    put("stat", single
      ? t("SCF wall time · single run", "SCF 总耗时 · 单次运行")
      : t("SCF wall time · median of " + row.repeat + " runs", "SCF 总耗时 · " + row.repeat + " 次中位数"));
    put("error", (row.error === 0 ? "0" : row.error.toExponential(2).replace("-", "−")) + " Eh");
    put("fallback", row.fallback + " / " + row.repeat);
    const hasCache = Number.isFinite(row.cache) && Number.isFinite(row.cap);
    byId("cache-cell").hidden = !hasCache;
    if (hasCache) put("cache", row.cache.toFixed(2) + " / " + row.cap + " MB");
    byId("raw").href = "https://github.com/ShokouP/Sk-pyscf-delta-k/blob/main/results/" + row.id + ".json";

    const notes = [];
    if (row.id.startsWith("large-")) {
      notes.push(t(
        "This cache exceeds the default 384 MB. The run used --memory 3200 --cap-mb 1500. Check disabled_reason in the JSON.",
        "该缓存超过默认的 384 MB。实测采用 --memory 3200 --cap-mb 1500。请查看 JSON 中的 disabled_reason。"
      ));
    }
    if (row.backend !== "df") notes.push(t(
      "Both solvers use four-center integrals for the final check. Delta K uses density fitting during trial iterations.",
      "两种求解器都用四中心积分做最终复查。增量 K 在试算中使用密度拟合。"
    ));
    if (row.id === "functionals-1" || row.id === "functionals-4") {
      notes.push(t("Iodine uses the def2-SVP scalar ECP.", "碘使用 def2-SVP 标量有效芯势。"));
    }
    if (row.fallback) notes.push(t(
      "The trial failed the target check. The elapsed time includes the return to native PySCF.",
      "试算未通过目标网格复查，耗时包括回退到原生 PySCF 的迭代。"
    ));
    if (single) notes.push(t(
      "One run per method. The ratio describes this run only.",
      "每种方法只运行一次，耗时比仅描述这次记录。"
    ));
    put("note", notes.join(chinese ? "" : " "));
    byId("note").hidden = !notes.length;
  }

  function updateChart({native, grid, delta}) {
    const hasGrid = Number.isFinite(grid);
    byId("grid-row").hidden = !hasGrid;
    put("grid-note", hasGrid
      ? t("The grid-only control keeps native J/K.", "双网格对照保留原生 J/K。")
      : t("No grid-only control was recorded for this case.", "本组没有单独测量双网格对照。"));
    // A slower trial can be the longest bar. Ratios use unrounded wall times.
    const longest = Math.max(native, delta, hasGrid ? grid : 0);
    for (const [key, seconds] of Object.entries({native, grid, delta})) {
      if (!Number.isFinite(seconds)) continue;
      put(key + "-time", seconds.toFixed(2) + " s");
      byId(key + "-bar").style.width = (100 * seconds / longest) + "%";
    }
    const change = (Math.abs(1 - delta / native) * 100).toFixed(1) + "%";
    const slower = delta > native;
    put("ratio", (native / delta).toFixed(2) + "×");
    put("motion", slower
      ? t(change + " more elapsed time", "用时增加 " + change)
      : t(change + " less elapsed time", "用时缩短 " + change));
    byId("record").classList.toggle("slower", slower);
  }

  function render(key, recordChoice = false) {
    const row = byKey.get(key) || initial;
    picker.value = row.id;
    updateDetails(row);
    updateChart(row.times);
    for (const link of caseLinks) {
      if (link.dataset.case === row.id) link.setAttribute("aria-current", "true");
      else link.removeAttribute("aria-current");
    }
    if (recordChoice && location.protocol !== "file:") {
      history.replaceState(history.state, "", suffix(row.id));
    }
    localeLink.href = localePath + (recordChoice || key || location.hash === "#benchmarks" ? suffix(row.id) : location.hash);
  }

  put("count", measured.length);
  picker.addEventListener("change", () => render(picker.value, true));
  function advance(step) {
    const index = (picker.selectedIndex + step + measured.length) % measured.length;
    render(measured[index].id, true);
  }
  byId("previous").addEventListener("click", () => advance(-1));
  byId("next").addEventListener("click", () => advance(1));
  for (const link of caseLinks) {
    link.addEventListener("click", event => {
      if (event.ctrlKey || event.metaKey || event.shiftKey || event.altKey || event.button !== 0) return;
      event.preventDefault();
      render(link.dataset.case, true);
      byId("benchmarks").scrollIntoView();
      picker.focus({preventScroll: true});
    });
  }
  showCopyButton(document.querySelector('[data-copy="link"]'), () => canonical + suffix(picker.value));
  window.addEventListener("popstate", () => render(readKey()));
  render(readKey());
  byId("picker").hidden = false;
})();
