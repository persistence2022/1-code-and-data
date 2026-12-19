function audit=geo_verify_unit_balance(model,result)
B=result.Balance;E=result.Energy;
assert(height(B)==3&&all(abs(B.AppliedMomentNorm_Nm-1)<1e-12)&&all(B.AppliedForceNorm_N==0));
energy=max(abs(E.SumElement_J-E.ExternalWork_J)./max(abs(E.ExternalWork_J),realmin));
force=max(B.ForceClosure_N);moment=max(B.MomentClosure_Nm);
audit=struct('MaxForceClosure_N',force,'MaxMomentClosure_Nm',moment,'MaxActualRelativeEnergyClosure',energy,'StaticRelativeResidual',result.Audit.max_static_relative_residual,'Passed',force<1e-6&&moment<1e-6&&energy<1e-6&&result.Audit.max_static_relative_residual<1e-6);
assert(all(arrayfun(@(c) isempty(c.element_loads_global_N_m)&&norm(c.gravity_m_s2)==0,model.cases)));
end
