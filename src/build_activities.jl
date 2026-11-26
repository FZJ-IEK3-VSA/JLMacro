# build_model, productions: Armington, sectors, factor markets, final demand.

"Regional Armington composites and the import activities."
function _produce_origins!(M, bld)
    (; region_arm, n, R, int_arm, d, con_arm, gov_arm, inv_arm, nvt_arm, BG, dutytax, Rg,
       two_level, PDV, miv, S, mduty, impcarb) = bld
    (ESUB_ARM_DM, ESUB_ARM, MIA, PMI, PFX, PWM) =
        _objs(M, :ESUB_ARM_DM, :ESUB_ARM, :MIA, :PMI, :PFX, :PWM)
    # Per-region Armington: a CES composite per (good, region) replacing origin varieties.
    armid = Dict{Tuple{Int,Int},Int}()
    arm_r = Int[]
    if region_arm || con_arm
        odem = zeros(n, R)
        if int_arm
            for j in 1:n, i in 1:n
                d.Z0[i, j] > 0 && (odem[i, d.region_of[j]] += d.Z0[i, j])
            end
        end
        con_arm && (odem .+= d.cons0)
        # the public rows buy only their positive cells; a negative is destocking, not a purchase
        for (v, on) in ((d.gov_r, gov_arm), (d.inv_r, inv_arm), (d.invnt_r, nvt_arm))
            on && (odem .+= max.(v, 0.0))
        end
        arm_orig = Vector{Vector{Int}}(); arm_g = Int[]; arm_out = Float64[]
        for r in 1:R, g in eachindex(BG)
            origins = [i for i in 1:n if d.base_of[i] == g && odem[i, r] > 0]
            isempty(origins) && continue
            armid[(g, r)] = length(arm_out) + 1
            push!(arm_orig, origins); push!(arm_g, g); push!(arm_r, r)
            push!(arm_out, sum(odem[i, r] for i in origins))
        end
        K = length(arm_out)
        @commodities(M, begin PCARM[1:K], (description = "Armington composite") end)
        @sectors(M, begin AC[1:K], (description = "Armington aggregator") end)
        duty(i, id) = dutytax(i, Rg[arm_r[id]])
        for id in 1:K
            g, rb = BG[arm_g[id]], Rg[arm_r[id]]
            fi = [i for i in arm_orig[id] if d.region_of[i] != arm_r[id]]
            dom = length(fi) < length(arm_orig[id])
            if two_level && dom && length(fi) > 1
                @production(M, AC[id], [t = 0, s = ESUB_ARM_DM[g, rb],
                        m => s = ESUB_ARM[g, rb]], begin
                    @output(PCARM[id], arm_out[id], t)
                    [@input(PDV[i, arm_r[id]], odem[i, arm_r[id]], s, taxes = duty(i, id))
                     for i in arm_orig[id] if d.region_of[i] == arm_r[id]]...
                    [@input(PDV[i, arm_r[id]], odem[i, arm_r[id]], m, taxes = duty(i, id))
                     for i in fi]...
                end)
            elseif two_level && dom && length(fi) == 1
                @production(M, AC[id], [t = 0, s = ESUB_ARM_DM[g, rb]], begin
                    @output(PCARM[id], arm_out[id], t)
                    [@input(PDV[i, arm_r[id]], odem[i, arm_r[id]], s, taxes = duty(i, id))
                     for i in arm_orig[id]]...
                end)
            else
                @production(M, AC[id], [t = 0, s = ESUB_ARM[g, rb]], begin
                    @output(PCARM[id], arm_out[id], t)
                    [@input(PDV[i, arm_r[id]], odem[i, arm_r[id]], s, taxes = duty(i, id))
                     for i in arm_orig[id]]...
                end)
            end
        end
    end

    # the import activity converts forex at the world price into the nested input
    for j in findall(miv)
        @production(M, MIA[S[j]], [t = 0, s = 0], begin
            @output(PMI[S[j]], d.imp0[j], t)
            @input(PFX, d.imp0[j] * PWM[S[j]], s, taxes = [mduty(j); impcarb(j)])
        end)
    end
    return (; armid, arm_r)
end

"Sector production, through the cell splice, KLEMS or the value-added form."
function _produce_sectors!(M, bld)
    (; cell_in, opts, d, n, NSK, miv, S, BG, rg, keep_external, pdv, dutytax, fueltax,
       outlegs, tel, PKV, plv, zq, zrp, kq, plq, paytaxes, payrp, kaptaxes, kaprp) = bld
    (Y, PWM, PMI, PFX, ESUB_CES, ESUB_LINEAR, SIGMA_E, SIGMA_M, SIGMA_KLE, SIGMA_KLEM, SIGMA_KL,
     SIGMA_L, SIGMA_HM, SIGMA_GEN, ESUB_ARM, ESUB_ARM_DM, ESUB_IMP) =
        _objs(M, :Y, :PWM, :PMI, :PFX, :ESUB_CES, :ESUB_LINEAR, :SIGMA_E, :SIGMA_M, :SIGMA_KLE,
                 :SIGMA_KLEM, :SIGMA_KL, :SIGMA_L, :SIGMA_HM, :SIGMA_GEN, :ESUB_ARM, :ESUB_ARM_DM,
                 :ESUB_IMP)
    intduty = cell_in(:intermediate)   # a duty follows the scope, not the routing
    gentech = opts.generation_nest == :technology ?
        [startswith(replace(s, r"^[^:\s]+:" => ""), "Production of electricity by")
         for s in d.sectors] : falses(n)
    for j in 1:n
        ints_e = [i for i in 1:n if d.Z0[i, j] > 0 && d.emask[i] && !gentech[i]]
        ints_g = [i for i in 1:n if d.Z0[i, j] > 0 && d.emask[i] && gentech[i]]
        ks = [k for k in 1:NSK if d.l0_skill[j, k] > 0]
        ks_lab, ks_hm = opts.skill_nesting == :nested ?
            (filter(==(1), ks), filter(>(1), ks)) : (ks, Int[])
        ints_m = [i for i in 1:n if d.Z0[i, j] > 0 && !d.emask[i] && d.mmask[i]]
        ints_o = [i for i in 1:n if d.Z0[i, j] > 0 && !d.emask[i] && !d.mmask[i]]
        allm = opts.klems_materials == :all
        ints_ot, ints_root = allm ? (ints_o, Int[]) : (Int[], ints_o)
        ess = [i for i in 1:n if d.Z0[i, j] > 0 && d.essential[i, j]]
        ness = [i for i in 1:n if d.Z0[i, j] > 0 && !d.essential[i, j]]
        all_i = [i for i in 1:n if d.Z0[i, j] > 0]

        if cell_in(:intermediate) || miv[j]
            cell_production!(M, opts, d, j, S, BG, Y, all_i, ints_e, ints_g, ints_m, ints_o,
                             ess, ness, ks_lab, ks_hm, rg,
                             !keep_external ? nothing :
                                 miv[j] ? d.imp0[j] : d.imp0[j] * PWM[S[j]],
                             miv[j] ? ESUB_IMP[S[j]] : nothing,
                             i -> pdv(i, d.region_of[j]),
                             i -> [(intduty ? dutytax(i, rg(j)) : Tax[]); fueltax(i, j)],
                             outlegs(j), tel(j),
                             miv[j] ? PMI[S[j]] : PFX, jj -> PKV[rg(jj), jj], plv,
                             i -> zq(i, j), i -> zrp(i, j), kq, plq, paytaxes(j),
                             k -> payrp(j, k),
                             kaptaxes(j), kaprp(j),
                             ESUB_CES, ESUB_LINEAR, SIGMA_E, SIGMA_M, SIGMA_KLE, SIGMA_KLEM,
                             SIGMA_KL, SIGMA_L, SIGMA_HM, SIGMA_GEN, ESUB_ARM, ESUB_ARM_DM)
        elseif opts.production == :klems
            _produce_klems!(M, bld, j, ints_e, ints_g, ints_m, ints_ot, ints_root, ks_lab, ks_hm)
        else
            _produce_va!(M, bld, j, all_i, ess, ness, ks_lab, ks_hm)
        end
    end
end

"KLEMS production of sector j."
function _produce_klems!(M, bld, j, ints_e, ints_g, ints_m, ints_ot, ints_root, ks_lab, ks_hm)
    (; opts, S, tel, PDV, outv, prodtaxes, d, dests, zq, zrp, fueltax, int_arm, armid,
       keep_external, PKV, rg, kq, kaptaxes, kaprp, PLV, plq, paytaxes, payrp) = bld
    (Y, SIGMA_KLEM, SIGMA_KLE, SIGMA_KL, SIGMA_E, SIGMA_M, SIGMA_GEN, SIGMA_L, SIGMA_HM, PCARM,
     PFX, PWM) =
        _objs(M, :Y, :SIGMA_KLEM, :SIGMA_KLE, :SIGMA_KL, :SIGMA_E, :SIGMA_M, :SIGMA_GEN, :SIGMA_L,
                 :SIGMA_HM, :PCARM, :PFX, :PWM)
    if opts.klems_nesting == :nested && opts.skills
        @production(M, Y[S[j]], [t = tel(j), s = 0, klem => s = SIGMA_KLEM[S[j]],
                kle => klem = SIGMA_KLE[S[j]], kl => kle = SIGMA_KL[S[j]],
                en => kle = SIGMA_E[S[j]], ma => klem = SIGMA_M[S[j]], ot => klem = 0,
                gen => en = SIGMA_GEN[S[j]], lab => kl = SIGMA_L[S[j]],
                hm => lab = SIGMA_HM[S[j]]], begin
            [@output(PDV[j, r], outv(j, r), t, taxes = prodtaxes(j, r),
                     reference_price = 1 - d.ty0[j]) for r in dests(j)]...
            [@input(PDV[i, d.region_of[j]], zq(i, j), en,
                    taxes = fueltax(i, j), reference_price = zrp(i, j))
             for i in ints_e if !int_arm]...
            [@input(PCARM[armid[(d.base_of[i], d.region_of[j])]], zq(i, j), en,
                    taxes = fueltax(i, j), reference_price = zrp(i, j))
             for i in ints_e if int_arm]...
            [@input(PDV[i, d.region_of[j]], zq(i, j), gen,
                    taxes = fueltax(i, j), reference_price = zrp(i, j))
             for i in ints_g if !int_arm]...
            [@input(PCARM[armid[(d.base_of[i], d.region_of[j])]], zq(i, j), gen,
                    taxes = fueltax(i, j), reference_price = zrp(i, j))
             for i in ints_g if int_arm]...
            [@input(PDV[i, d.region_of[j]], zq(i, j), ma,
                    taxes = fueltax(i, j), reference_price = zrp(i, j))
             for i in ints_m if !int_arm]...
            [@input(PCARM[armid[(d.base_of[i], d.region_of[j])]], zq(i, j), ma,
                    taxes = fueltax(i, j), reference_price = zrp(i, j))
             for i in ints_m if int_arm]...
            [@input(PDV[i, d.region_of[j]], zq(i, j), ot,
                    taxes = fueltax(i, j), reference_price = zrp(i, j))
             for i in ints_ot if !int_arm]...
            [@input(PCARM[armid[(d.base_of[i], d.region_of[j])]], zq(i, j), ot,
                    taxes = fueltax(i, j), reference_price = zrp(i, j))
             for i in ints_ot if int_arm]...
            [@input(PDV[i, d.region_of[j]], zq(i, j), s,
                    taxes = fueltax(i, j), reference_price = zrp(i, j))
             for i in ints_root if !int_arm]...
            [@input(PCARM[armid[(d.base_of[i], d.region_of[j])]], zq(i, j), s,
                    taxes = fueltax(i, j), reference_price = zrp(i, j))
             for i in ints_root if int_arm]...
            [@input(PFX, d.imp0[j] * PWM[S[j]], s) for _ in 1:1 if keep_external]...
            [@input(PKV[rg(j), j], kq(j), kl, taxes = kaptaxes(j),
                    reference_price = kaprp(j)) for _ in 1:1 if d.kd0[j] > 0]...
            [@input(PLV[j, k], plq(j, k), lab, taxes = paytaxes(j),
                    reference_price = payrp(j, k)) for k in ks_lab]...
            [@input(PLV[j, k], plq(j, k), hm, taxes = paytaxes(j),
                    reference_price = payrp(j, k)) for k in ks_hm]...
        end)
    elseif opts.klems_nesting == :nested
        @production(M, Y[S[j]], [t = tel(j), s = 0, klem => s = SIGMA_KLEM[S[j]],
                kle => klem = SIGMA_KLE[S[j]], kl => kle = SIGMA_KL[S[j]],
                en => kle = SIGMA_E[S[j]], ma => klem = SIGMA_M[S[j]], ot => klem = 0,
                gen => en = SIGMA_GEN[S[j]]], begin
            [@output(PDV[j, r], outv(j, r), t, taxes = prodtaxes(j, r),
                     reference_price = 1 - d.ty0[j]) for r in dests(j)]...
            [@input(PDV[i, d.region_of[j]], zq(i, j), en,
                    taxes = fueltax(i, j), reference_price = zrp(i, j))
             for i in ints_e if !int_arm]...
            [@input(PCARM[armid[(d.base_of[i], d.region_of[j])]], zq(i, j), en,
                    taxes = fueltax(i, j), reference_price = zrp(i, j))
             for i in ints_e if int_arm]...
            [@input(PDV[i, d.region_of[j]], zq(i, j), gen,
                    taxes = fueltax(i, j), reference_price = zrp(i, j))
             for i in ints_g if !int_arm]...
            [@input(PCARM[armid[(d.base_of[i], d.region_of[j])]], zq(i, j), gen,
                    taxes = fueltax(i, j), reference_price = zrp(i, j))
             for i in ints_g if int_arm]...
            [@input(PDV[i, d.region_of[j]], zq(i, j), ma,
                    taxes = fueltax(i, j), reference_price = zrp(i, j))
             for i in ints_m if !int_arm]...
            [@input(PCARM[armid[(d.base_of[i], d.region_of[j])]], zq(i, j), ma,
                    taxes = fueltax(i, j), reference_price = zrp(i, j))
             for i in ints_m if int_arm]...
            [@input(PDV[i, d.region_of[j]], zq(i, j), ot,
                    taxes = fueltax(i, j), reference_price = zrp(i, j))
             for i in ints_ot if !int_arm]...
            [@input(PCARM[armid[(d.base_of[i], d.region_of[j])]], zq(i, j), ot,
                    taxes = fueltax(i, j), reference_price = zrp(i, j))
             for i in ints_ot if int_arm]...
            [@input(PDV[i, d.region_of[j]], zq(i, j), s,
                    taxes = fueltax(i, j), reference_price = zrp(i, j))
             for i in ints_root if !int_arm]...
            [@input(PCARM[armid[(d.base_of[i], d.region_of[j])]], zq(i, j), s,
                    taxes = fueltax(i, j), reference_price = zrp(i, j))
             for i in ints_root if int_arm]...
            [@input(PFX, d.imp0[j] * PWM[S[j]], s) for _ in 1:1 if keep_external]...
            [@input(PKV[rg(j), j], kq(j), kl, taxes = kaptaxes(j),
                    reference_price = kaprp(j)) for _ in 1:1 if d.kd0[j] > 0]...
            [@input(PLV[j, 1], plq(j, 1), kl, taxes = paytaxes(j),
                    reference_price = payrp(j, 1)) for _ in 1:1 if d.l0[j] > 0]...
        end)
    elseif opts.skills
        @production(M, Y[S[j]], [t = tel(j), s = 0, kle => s = SIGMA_KLE[S[j]],
                kl => kle = SIGMA_KL[S[j]], en => kle = SIGMA_E[S[j]],
                ma => kle = SIGMA_M[S[j]], ot => kle = 0, gen => en = SIGMA_GEN[S[j]],
                lab => kl = SIGMA_L[S[j]], hm => lab = SIGMA_HM[S[j]]], begin
            [@output(PDV[j, r], outv(j, r), t, taxes = prodtaxes(j, r),
                     reference_price = 1 - d.ty0[j]) for r in dests(j)]...
            [@input(PDV[i, d.region_of[j]], zq(i, j), en,
                    taxes = fueltax(i, j), reference_price = zrp(i, j))
             for i in ints_e if !int_arm]...
            [@input(PCARM[armid[(d.base_of[i], d.region_of[j])]], zq(i, j), en,
                    taxes = fueltax(i, j), reference_price = zrp(i, j))
             for i in ints_e if int_arm]...
            [@input(PDV[i, d.region_of[j]], zq(i, j), gen,
                    taxes = fueltax(i, j), reference_price = zrp(i, j))
             for i in ints_g if !int_arm]...
            [@input(PCARM[armid[(d.base_of[i], d.region_of[j])]], zq(i, j), gen,
                    taxes = fueltax(i, j), reference_price = zrp(i, j))
             for i in ints_g if int_arm]...
            [@input(PDV[i, d.region_of[j]], zq(i, j), ma,
                    taxes = fueltax(i, j), reference_price = zrp(i, j))
             for i in ints_m if !int_arm]...
            [@input(PCARM[armid[(d.base_of[i], d.region_of[j])]], zq(i, j), ma,
                    taxes = fueltax(i, j), reference_price = zrp(i, j))
             for i in ints_m if int_arm]...
            [@input(PDV[i, d.region_of[j]], zq(i, j), ot,
                    taxes = fueltax(i, j), reference_price = zrp(i, j))
             for i in ints_ot if !int_arm]...
            [@input(PCARM[armid[(d.base_of[i], d.region_of[j])]], zq(i, j), ot,
                    taxes = fueltax(i, j), reference_price = zrp(i, j))
             for i in ints_ot if int_arm]...
            [@input(PDV[i, d.region_of[j]], zq(i, j), s,
                    taxes = fueltax(i, j), reference_price = zrp(i, j))
             for i in ints_root if !int_arm]...
            [@input(PCARM[armid[(d.base_of[i], d.region_of[j])]], zq(i, j), s,
                    taxes = fueltax(i, j), reference_price = zrp(i, j))
             for i in ints_root if int_arm]...
            [@input(PFX, d.imp0[j] * PWM[S[j]], s) for _ in 1:1 if keep_external]...
            [@input(PKV[rg(j), j], kq(j), kl, taxes = kaptaxes(j),
                    reference_price = kaprp(j)) for _ in 1:1 if d.kd0[j] > 0]...
            [@input(PLV[j, k], plq(j, k), lab, taxes = paytaxes(j),
                    reference_price = payrp(j, k)) for k in ks_lab]...
            [@input(PLV[j, k], plq(j, k), hm, taxes = paytaxes(j),
                    reference_price = payrp(j, k)) for k in ks_hm]...
        end)
    else
        @production(M, Y[S[j]], [t = tel(j), s = 0, kle => s = SIGMA_KLE[S[j]],
                kl => kle = SIGMA_KL[S[j]], en => kle = SIGMA_E[S[j]],
                ma => kle = SIGMA_M[S[j]], ot => kle = 0,
                gen => en = SIGMA_GEN[S[j]]], begin
            [@output(PDV[j, r], outv(j, r), t, taxes = prodtaxes(j, r),
                     reference_price = 1 - d.ty0[j]) for r in dests(j)]...
            [@input(PDV[i, d.region_of[j]], zq(i, j), en,
                    taxes = fueltax(i, j), reference_price = zrp(i, j))
             for i in ints_e if !int_arm]...
            [@input(PCARM[armid[(d.base_of[i], d.region_of[j])]], zq(i, j), en,
                    taxes = fueltax(i, j), reference_price = zrp(i, j))
             for i in ints_e if int_arm]...
            [@input(PDV[i, d.region_of[j]], zq(i, j), gen,
                    taxes = fueltax(i, j), reference_price = zrp(i, j))
             for i in ints_g if !int_arm]...
            [@input(PCARM[armid[(d.base_of[i], d.region_of[j])]], zq(i, j), gen,
                    taxes = fueltax(i, j), reference_price = zrp(i, j))
             for i in ints_g if int_arm]...
            [@input(PDV[i, d.region_of[j]], zq(i, j), ma,
                    taxes = fueltax(i, j), reference_price = zrp(i, j))
             for i in ints_m if !int_arm]...
            [@input(PCARM[armid[(d.base_of[i], d.region_of[j])]], zq(i, j), ma,
                    taxes = fueltax(i, j), reference_price = zrp(i, j))
             for i in ints_m if int_arm]...
            [@input(PDV[i, d.region_of[j]], zq(i, j), ot,
                    taxes = fueltax(i, j), reference_price = zrp(i, j))
             for i in ints_ot if !int_arm]...
            [@input(PCARM[armid[(d.base_of[i], d.region_of[j])]], zq(i, j), ot,
                    taxes = fueltax(i, j), reference_price = zrp(i, j))
             for i in ints_ot if int_arm]...
            [@input(PDV[i, d.region_of[j]], zq(i, j), s,
                    taxes = fueltax(i, j), reference_price = zrp(i, j))
             for i in ints_root if !int_arm]...
            [@input(PCARM[armid[(d.base_of[i], d.region_of[j])]], zq(i, j), s,
                    taxes = fueltax(i, j), reference_price = zrp(i, j))
             for i in ints_root if int_arm]...
            [@input(PFX, d.imp0[j] * PWM[S[j]], s) for _ in 1:1 if keep_external]...
            [@input(PKV[rg(j), j], kq(j), kl, taxes = kaptaxes(j),
                    reference_price = kaprp(j)) for _ in 1:1 if d.kd0[j] > 0]...
            [@input(PLV[j, 1], plq(j, 1), kl, taxes = paytaxes(j),
                    reference_price = payrp(j, 1)) for _ in 1:1 if d.l0[j] > 0]...
        end)
    end
end

"Value-added production of sector j under the intermediate nest."
function _produce_va!(M, bld, j, all_i, ess, ness, ks_lab, ks_hm)
    (; opts, S, tel, PDV, outv, prodtaxes, d, dests, zq, zrp, fueltax, int_arm, armid,
       keep_external, PKV, rg, kq, kaptaxes, kaprp, PLV, plq, paytaxes, payrp) = bld
    (ESUB_CES, ESUB_LINEAR, Y, SIGMA_KL, SIGMA_L, SIGMA_HM, PCARM, PFX, PWM) =
        _objs(M, :ESUB_CES, :ESUB_LINEAR, :Y, :SIGMA_KL, :SIGMA_L, :SIGMA_HM, :PCARM, :PFX, :PWM)
    esub_int = ne_esub(opts, ESUB_CES, ESUB_LINEAR, S[j])
    top = opts.production in (:ces, :linear) ? Int[] :
          opts.production == :leontief ? all_i : ess
    sub = opts.production in (:ces, :linear) ? all_i :
          opts.production == :leontief ? Int[] : ness
    if opts.skills
        @production(M, Y[S[j]], [t = tel(j), s = 0, ne => s = esub_int,
                va => s = SIGMA_KL[S[j]], lab => va = SIGMA_L[S[j]],
                hm => lab = SIGMA_HM[S[j]]], begin
            [@output(PDV[j, r], outv(j, r), t, taxes = prodtaxes(j, r),
                     reference_price = 1 - d.ty0[j]) for r in dests(j)]...
            [@input(PDV[i, d.region_of[j]], zq(i, j), s,
                    taxes = fueltax(i, j), reference_price = zrp(i, j))
             for i in top if !int_arm]...
            [@input(PCARM[armid[(d.base_of[i], d.region_of[j])]], zq(i, j), s,
                    taxes = fueltax(i, j), reference_price = zrp(i, j))
             for i in top if int_arm]...
            [@input(PDV[i, d.region_of[j]], zq(i, j), ne,
                    taxes = fueltax(i, j), reference_price = zrp(i, j))
             for i in sub if !int_arm]...
            [@input(PCARM[armid[(d.base_of[i], d.region_of[j])]], zq(i, j), ne,
                    taxes = fueltax(i, j), reference_price = zrp(i, j))
             for i in sub if int_arm]...
            [@input(PFX, d.imp0[j] * PWM[S[j]], s) for _ in 1:1 if keep_external]...
            [@input(PKV[rg(j), j], kq(j), va, taxes = kaptaxes(j),
                    reference_price = kaprp(j)) for _ in 1:1 if d.kd0[j] > 0]...
            [@input(PLV[j, k], plq(j, k), lab, taxes = paytaxes(j),
                    reference_price = payrp(j, k)) for k in ks_lab]...
            [@input(PLV[j, k], plq(j, k), hm, taxes = paytaxes(j),
                    reference_price = payrp(j, k)) for k in ks_hm]...
        end)
    else
        @production(M, Y[S[j]], [t = tel(j), s = 0, ne => s = esub_int,
                va => s = SIGMA_KL[S[j]]], begin
            [@output(PDV[j, r], outv(j, r), t, taxes = prodtaxes(j, r),
                     reference_price = 1 - d.ty0[j]) for r in dests(j)]...
            [@input(PDV[i, d.region_of[j]], zq(i, j), s,
                    taxes = fueltax(i, j), reference_price = zrp(i, j))
             for i in top if !int_arm]...
            [@input(PCARM[armid[(d.base_of[i], d.region_of[j])]], zq(i, j), s,
                    taxes = fueltax(i, j), reference_price = zrp(i, j))
             for i in top if int_arm]...
            [@input(PDV[i, d.region_of[j]], zq(i, j), ne,
                    taxes = fueltax(i, j), reference_price = zrp(i, j))
             for i in sub if !int_arm]...
            [@input(PCARM[armid[(d.base_of[i], d.region_of[j])]], zq(i, j), ne,
                    taxes = fueltax(i, j), reference_price = zrp(i, j))
             for i in sub if int_arm]...
            [@input(PFX, d.imp0[j] * PWM[S[j]], s) for _ in 1:1 if keep_external]...
            [@input(PKV[rg(j), j], kq(j), va, taxes = kaptaxes(j),
                    reference_price = kaprp(j)) for _ in 1:1 if d.kd0[j] > 0]...
            [@input(PLV[j, 1], plq(j, 1), va, taxes = paytaxes(j),
                    reference_price = payrp(j, 1)) for _ in 1:1 if d.l0[j] > 0]...
        end)
    end
end

"Labour and capital transformation into sector varieties."
function _produce_factor_cet!(M, bld)
    (; lab_cet, LTK, Rg, opts, SK, Jr, lcix, elcm, PLV, payf, lb0, S, capk_cet, KTR, d,
       kapf, ridx) = bld
    (PLS, PL, LT, LSCJ, KT, ESUB_CAP_CET, PKJ, KSCJ, PK) =
        _objs(M, :PLS, :PL, :LT, :LSCJ, :KT, :ESUB_CAP_CET, :PKJ, :KSCJ, :PK)
    if lab_cet
        for (id, (r, k)) in enumerate(LTK)
            rr = Rg[r]
            PLRK = opts.skills ? PLS[rr, SK[k]] : PL[rr]
            JL = [j for j in Jr[rr] if haskey(lcix, (j, k))]
            @production(M, LT[id], [t = elcm[r, k], s = 0], begin
                [@output(PLV[j, k], payf[r] * lb0(j, k) * LSCJ[S[j]], t) for j in JL]...
                # LSCJ reallocates a given regional supply; only relative scales matter
                @input(PLRK, payf[r] * sum(lb0(j, k) * LSCJ[S[j]] for j in JL), s)
            end)
        end
    end
    if capk_cet
        for rr in KTR
            JK = [j for j in Jr[rr] if d.kd0[j] > 0]
            @production(M, KT[rr], [t = ESUB_CAP_CET[rr], s = 0], begin
                [@output(PKJ[S[j]], kapf[ridx(rr)] * d.kd0[j] * KSCJ[S[j]], t) for j in JK]...
                # KSCJ reallocates a given regional stock; only relative scales matter
                @input(PK[rr], kapf[ridx(rr)] * sum(d.kd0[j] * KSCJ[S[j]] for j in JK), s)
            end)
        end
    end
end

"Regional export composites."
function _produce_exports!(M, bld)
    (; xnest, XRG, keep_external, d, rg, n, opts, S) = bld
    (ESUB_XR, PD) = _objs(M, :ESUB_XR, :PD)
    XR = xnest ? XRG : String[]
    xnest && keep_external && isempty(XR) &&
        @warn "export_nesting = :region: no sector exports, so the nest holds nothing" maxlog = 1
    if !isempty(XR)
        few = [rr for rr in XR if count(d.exp0[i] > 0 && rg(i) == rr for i in 1:n) < 2]
        opts.esub_xr isa AbstractVector && !isempty(few) &&
            @warn "esub_xr is inert in $(join(few, ", ")), which export one good" maxlog = 1
        @commodities(M, begin PXR[XR], (description = "Regional export composite") end)
        @sectors(M, begin XA[XR], (description = "Export aggregator") end)
        for rr in XR
            JX = [i for i in 1:n if d.exp0[i] > 0 && rg(i) == rr]
            @production(M, XA[rr], [t = 0, s = ESUB_XR[rr]], begin
                @output(PXR[rr], sum(d.exp0[JX]), t)
                [@input(PD[S[i]], d.exp0[i], s) for i in JX]...
            end)
        end
    end
    return (; XR)
end

"Household consumption activities."
function _produce_consumption!(M, bld)
    (; opts, htix, d, gu, govtax, tcr, Rg, PDV, con_arm, armid, keep_external, R, cell_in,
       BG, pdv, dutytax, two_level, n, hhfuel) = bld
    (HT, PDH, PCARM, PFX, CA, PC, ESUB_C, ESUB_ARM, ESUB_ARM_DM, CHHP) =
        _objs(M, :HT, :PDH, :PCARM, :PFX, :CA, :PC, :ESUB_C, :ESUB_ARM, :ESUB_ARM_DM, :CHHP)
    hcon = hhfuel ? hh_content(d) : zeros(0, 0)
    # dividing by the leg's own price makes the levy specific, as the fuel legs are
    hlevy(c, i, r) = !hhfuel || hcon[i, r] <= 0 ? Tax[] :
        govtax(CHHP[Rg[r]] * hcon[i, r] / c, Rg[r])
    if opts.les
        for ((i, r), k) in sort(collect(htix), by = last)
            cir = d.cons0[i, r]
            @production(M, HT[k], [t = 0, s = 0], begin
                @output(PDH[k], cir * gu[r], t, taxes = govtax(tcr(Rg[r]), Rg[r]),
                        reference_price = 1 - d.tc0[r])
                [@input(PDV[i, r], cir, s, taxes = hlevy(PDV[i, r], i, r))
                 for _ in 1:1 if !con_arm]...
                [@input(PCARM[armid[(d.base_of[i], r)]], cir, s,
                        taxes = hlevy(PCARM[armid[(d.base_of[i], r)]], i, r))
                 for _ in 1:1 if con_arm]...
                [@input(PFX, d.m_c0[r] * cir / sum(d.cons0[:, r]), s)
                 for _ in 1:1 if keep_external]...
            end)
        end
    else
        for r in 1:R
            mc = keep_external ? d.m_c0[r] : nothing
            if cell_in(:consumption)
                cell_final!(M, d, BG, CA[Rg[r]], PC[Rg[r]], d.c0_r[r], ESUB_C[Rg[r]],
                            (@view d.cons0[:, r]), Rg[r], i -> pdv(i, r),
                            i -> [dutytax(i, Rg[r]); hlevy(pdv(i, r), i, r)], PFX, mc,
                            govtax(tcr(Rg[r]), Rg[r]), 1 - d.tc0[r], ESUB_ARM, ESUB_ARM_DM,
                            two_level)
                continue
            end
            @production(M, CA[Rg[r]], [t = 0, s = ESUB_C[Rg[r]]], begin
                @output(PC[Rg[r]], d.c0_r[r], t, taxes = govtax(tcr(Rg[r]), Rg[r]),
                        reference_price = 1 - d.tc0[r])
                [@input(PDV[i, r], d.cons0[i, r], s, taxes = hlevy(PDV[i, r], i, r))
                 for i in 1:n if d.cons0[i, r] > 0 && !con_arm]...
                [@input(PCARM[armid[(d.base_of[i], r)]], d.cons0[i, r], s,
                        taxes = hlevy(PCARM[armid[(d.base_of[i], r)]], i, r))
                 for i in 1:n if d.cons0[i, r] > 0 && con_arm]...
                [@input(PFX, mc, s) for _ in 1:1 if keep_external]...
            end)
        end
    end
end

"Government, investment and inventory activities."
function _produce_public!(M, bld)
    (; pub_regional, R, cell_in, d, BG, Rg, pb, eg, pdv, dutytax, keep_external, govtax,
       tgr, two_level, PDV, n, gov_arm, armid, ei, tir, inv_arm, nvt_arm, nb, natw, tgn, S,
       tin) = bld
    (GA, PG, PFX, ESUB_ARM, ESUB_ARM_DM, PCARM, IA, PINV, NVA, PNV, PD, ALPHA) =
        _objs(M, :GA, :PG, :PFX, :ESUB_ARM, :ESUB_ARM_DM, :PCARM, :IA, :PINV, :NVA, :PNV, :PD,
              :ALPHA)
    if pub_regional
        for r in 1:R
            if cell_in(:government)
                cell_final!(M, d, BG, GA[Rg[r]], PG[Rg[r]], pb.g[r], eg[r],
                            (@view d.gov_r[:, r]), Rg[r], i -> pdv(i, r),
                            i -> dutytax(i, Rg[r]), PFX,
                            keep_external ? pb.mg[r] : nothing, govtax(tgr(Rg[r]), Rg[r]),
                            1 - d.tg0[r], ESUB_ARM, ESUB_ARM_DM, two_level)
            else
                @production(M, GA[Rg[r]], [t = 0, s = eg[r]], begin
                    @output(PG[Rg[r]], pb.g[r], t, taxes = govtax(tgr(Rg[r]), Rg[r]),
                            reference_price = 1 - d.tg0[r])
                    [@input(PDV[i, r], d.gov_r[i, r], s) for i in 1:n if d.gov_r[i, r] > 0 && !gov_arm]...
                    [@input(PCARM[armid[(d.base_of[i], r)]], d.gov_r[i, r], s)
                     for i in 1:n if d.gov_r[i, r] > 0 && gov_arm]...
                    [@input(PFX, pb.mg[r], s) for _ in 1:1 if keep_external]...
                end)
            end
            if cell_in(:investment)
                cell_final!(M, d, BG, IA[Rg[r]], PINV[Rg[r]], pb.i[r], ei[r],
                            (@view d.inv_r[:, r]), Rg[r], i -> pdv(i, r),
                            i -> dutytax(i, Rg[r]), PFX,
                            keep_external ? pb.mi[r] : nothing, govtax(tir(Rg[r]), Rg[r]),
                            1 - d.ti0[r], ESUB_ARM, ESUB_ARM_DM, two_level)
            else
                @production(M, IA[Rg[r]], [t = 0, s = ei[r]], begin
                    @output(PINV[Rg[r]], pb.i[r], t, taxes = govtax(tir(Rg[r]), Rg[r]),
                            reference_price = 1 - d.ti0[r])
                    [@input(PDV[i, r], d.inv_r[i, r], s) for i in 1:n if d.inv_r[i, r] > 0 && !inv_arm]...
                    [@input(PCARM[armid[(d.base_of[i], r)]], d.inv_r[i, r], s)
                     for i in 1:n if d.inv_r[i, r] > 0 && inv_arm]...
                    [@input(PFX, pb.mi[r], s) for _ in 1:1 if keep_external]...
                end)
            end
            pb.n[r] > 0 || continue
            if cell_in(:inventory)
                cell_final!(M, d, BG, NVA[Rg[r]], PNV[Rg[r]], pb.n[r], 0,
                            (@view d.invnt_r[:, r]), Rg[r], i -> pdv(i, r),
                            i -> dutytax(i, Rg[r]), PFX,
                            keep_external && pb.mn[r] > 0 ? pb.mn[r] : nothing, Tax[], 1,
                            ESUB_ARM, ESUB_ARM_DM, two_level)
                continue
            end
            @production(M, NVA[Rg[r]], [t = 0, s = 0], begin
                @output(PNV[Rg[r]], pb.n[r], t)
                [@input(PDV[i, r], d.invnt_r[i, r], s) for i in 1:n if d.invnt_r[i, r] > 0 && !nvt_arm]...
                [@input(PCARM[armid[(d.base_of[i], r)]], d.invnt_r[i, r], s)
                 for i in 1:n if d.invnt_r[i, r] > 0 && nvt_arm]...
                [@input(PFX, pb.mn[r], s) for _ in 1:1 if keep_external && pb.mn[r] > 0]...
            end)
        end
    else
        gov0 = vec(sum(d.gov_r, dims = 2))
        inv0 = vec(sum(d.inv_r, dims = 2))
        invnt0 = vec(sum(d.invnt_r, dims = 2))
        mg, mi, mn = (sum(national_imports(m)) for m in (d.m_g0, d.m_i0, d.m_n0))
        blocks(v) = (q = national_cells(v); [(q[:, r], Rg[r], "_" * Rg[r]) for r in 1:R])
        valblk(act, pout, out, taxes, refp, esub, v, m, cat, sym) =
            national_final!(M, d, BG, act, pout, out, taxes, refp, esub, national_cells(v),
                            keep_external ? national_imports(m) : nothing, rb -> ALPHA[sym, rb],
                            i -> PD[S[i]], dutytax, PFX, ESUB_ARM, ESUB_ARM_DM, two_level,
                            cell_in(cat))
        if ALPHA !== nothing
            valblk(GA, PG, nb.g, natw(tgn), 1 - tgn, eg, d.gov_r, d.m_g0, :government, "GA")
            valblk(IA, PINV, nb.i, natw(tin), 1 - tin, ei, d.inv_r, d.m_i0, :investment, "IA")
            nb.n > 0 && valblk(NVA, PNV, nb.n, Tax[], 1, zeros(R), d.invnt_r, d.m_n0,
                               :inventory, "NVA")
        else
            if cell_in(:government)
                cell_final!(M, d, BG, GA, PG, nb.g, eg[1], blocks(d.gov_r), i -> PD[S[i]],
                            dutytax, PFX, keep_external ? mg : nothing, natw(tgn),
                            1 - tgn, ESUB_ARM, ESUB_ARM_DM, two_level, true)
            else
                @production(M, GA, [t = 0, s = eg[1]], begin
                    @output(PG, nb.g, t, taxes = natw(tgn), reference_price = 1 - tgn)
                    [@input(PD[S[i]], gov0[i], s) for i in 1:n if gov0[i] > 0]...
                    [@input(PFX, mg, s) for _ in 1:1 if keep_external]...
                end)
            end
            if cell_in(:investment)
                cell_final!(M, d, BG, IA, PINV, nb.i, ei[1], blocks(d.inv_r), i -> PD[S[i]],
                            dutytax, PFX, keep_external ? mi : nothing, natw(tin),
                            1 - tin, ESUB_ARM, ESUB_ARM_DM, two_level, true)
            else
                @production(M, IA, [t = 0, s = ei[1]], begin
                    @output(PINV, nb.i, t, taxes = natw(tin), reference_price = 1 - tin)
                    [@input(PD[S[i]], inv0[i], s) for i in 1:n if inv0[i] > 0]...
                    [@input(PFX, mi, s) for _ in 1:1 if keep_external]...
                end)
            end
            if nb.n > 0
                @production(M, NVA, [t = 0, s = 0], begin
                    @output(PNV, nb.n, t)
                    [@input(PD[S[i]], invnt0[i], s) for i in 1:n if invnt0[i] > 0]...
                    [@input(PFX, mn, s) for _ in 1:1 if keep_external && mn > 0]...
                end)
            end
        end
    end
    return (; gov0 = !pub_regional ? gov0 : nothing, inv0 = !pub_regional ? inv0 : nothing,
              invnt0 = !pub_regional ? invnt0 : nothing)
end
