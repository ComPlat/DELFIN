from __future__ import annotations

from html import escape


def controls_html(bio: dict) -> str:
    options = '<option value="__all__">All chains</option>' + ''.join(
        f'<option value="{escape(chain, quote=True)}">{escape(chain or "(blank)")}</option>'
        for chain in bio["chains"]
    )
    return (
        '<span class="delfin-bio-controls" style="display:flex;gap:8px;align-items:center;flex-wrap:wrap;">'
        f'<label>Chain <select class="delfin-bio-chain">{options}</select></label>'
        '<label><input type="checkbox" class="delfin-bio-waters"> Waters</label></span>'
    )


# Inserted inside the chat viewer closure, preserving its shared style state.
CHAT_STYLE_JS = r"""
        function applyBioStyle(viewer, bio, state) {
            var colors = ['#628fbf', '#7fa88e', '#be9b68', '#9b85b8'];
            viewer.setStyle({}, {});
            viewer.removeAllShapes();
            bio.chains.forEach(function(chain, index) {
                if (state.chain !== '__all__' && state.chain !== chain) return;
                viewer.setStyle({chain: chain}, {cartoon: {color: colors[index % colors.length]}});
                viewer.addStyle({chain: chain, hetflag: true}, {stick: {radius: 0.18}});
            });
            var site = bio.binding_site;
            if (site && site.kind === 'binding_box') {
                viewer.addBox({center: {x: site.center[0], y: site.center[1], z: site.center[2]},
                    dimensions: {w: site.size[0], h: site.size[1], d: site.size[2]},
                    color: '#bb781e', wireframe: true, opacity: 0.7});
            } else if (site && bio.binding_site_serials && bio.binding_site_serials.length) {
                var selected = {serial: bio.binding_site_serials};
                if (state.chain !== '__all__') selected.chain = state.chain;
                viewer.addStyle(selected, {stick: {radius: 0.23, color: '#bb781e'}});
            }
            if (bio.water_residue_names.length) {
                viewer.setStyle({resn: bio.water_residue_names}, {});
                if (state.waters) {
                    var waters = {resn: bio.water_residue_names};
                    if (state.chain !== '__all__') waters.chain = state.chain;
                    viewer.setStyle(waters, {sphere: {scale: 0.25, color: '#9bbfe0'}});
                }
            }
        }

        function wireBio(card, viewer, root) {
            var bio = card.__delfinMol3DBio;
            if (!bio) return;
            root = root || card;
            var chain = root.querySelector('.delfin-bio-chain');
            var waters = root.querySelector('.delfin-bio-waters');
            var state = card.__delfinMol3DBioState || {chain: '__all__', waters: false};
            card.__delfinMol3DBioState = state;
            if (chain) chain.value = state.chain;
            if (waters) waters.checked = state.waters;
            function update() {
                if (chain) state.chain = chain.value;
                if (waters) state.waters = waters.checked;
                applyBioStyle(viewer, bio, state);
                viewer.render();
                if (card.__delfinViewer && card.__delfinViewer !== viewer) {
                    applyBioStyle(card.__delfinViewer, bio, state);
                    card.__delfinViewer.render();
                    var originalChain = card.querySelector('.delfin-bio-chain');
                    var originalWaters = card.querySelector('.delfin-bio-waters');
                    if (originalChain) originalChain.value = state.chain;
                    if (originalWaters) originalWaters.checked = state.waters;
                }
            }
            if (chain) chain.onchange = update;
            if (waters) waters.onchange = update;
            applyBioStyle(viewer, bio, state);
        }

        // The look of a molecule comes from the global viewer settings,
        // carried on the card (data-mol3d-style, data-mol3d-config); the
        // inline card and its fullscreen view both read it here, so the
        // two differ only in size. A style is applied AFTER the model is
        // added: 3Dmol's setStyle on an empty viewer styles no atoms, and
        // the model then draws in the library default (thin lines).
        var FALLBACK_STYLE = {stick: {radius: 0.12}, sphere: {scale: 0.22}};
        function lookOf(card) {
            if (!card.__delfinMol3DStyle) {
                var st = card.getAttribute('data-mol3d-style');
                if (st) { try { card.__delfinMol3DStyle = JSON.parse(st); } catch (e) {} }
            }
            if (!card.__delfinMol3DConfig) {
                var cf = card.getAttribute('data-mol3d-config');
                if (cf) { try { card.__delfinMol3DConfig = JSON.parse(cf); } catch (e) {} }
            }
            var config = {};
            var src = card.__delfinMol3DConfig || {backgroundColor: 'white'};
            for (var k in src) config[k] = src[k];
            return {style: card.__delfinMol3DStyle || FALLBACK_STYLE,
                    config: config};
        }

"""
