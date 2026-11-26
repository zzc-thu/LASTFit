    do k=1-overlap, nz_local+overlap
        do j=1,ny
            do i=1-overlap, nx_local+overlap
               rho(i,j,k) = ucons0(1,i,j,k)
                 u(i,j,k) = ucons0(2,i,j,k)/ucons0(1,i,j,k)
                 v(i,j,k) = ucons0(3,i,j,k)/ucons0(1,i,j,k)
                 w(i,j,k) = ucons0(4,i,j,k)/ucons0(1,i,j,k)
                 p(i,j,k) = (gamma-1.d0)*(ucons0(5,i,j,k)-0.5d0*rho(i,j,k)*(u(i,j,k)**2.d0+v(i,j,k)**2.d0+w(i,j,k)**2.d0))
                 t(i,j,k) = gamma * mach_ref * mach_ref * p(i,j,k) / rho(i,j,k)
                cs(i,j,k) = sqrt(gamma * p(i,j,k) / rho(i,j,k))
                bigu_xi(i,j,k) = u(i,j,k)*  dxidx(i,j,k) &
                              &+ v(i,j,k)*  dxidy(i,j,k) &
                              &+ w(i,j,k)*  dxidz(i,j,k) + dxidt(i,j,k)
               bigu_eta(i,j,k) = u(i,j,k)* detadx(i,j,k) &
                              &+ v(i,j,k)* detady(i,j,k) &
                              &+ w(i,j,k)* detadz(i,j,k) + detadt(i,j,k)
              bigu_zeta(i,j,k) = u(i,j,k)* dzetadx(i,j,k) &
                              &+ v(i,j,k)* dzetady(i,j,k) &
                              &+ w(i,j,k)* dzetadz(i,j,k) + dzetadt(i,j,k)
                
               call utoflux_cpg3d1(rho(i,j,k),u(i,j,k),v(i,j,k),w(i,j,k),p(i,j,k),&
                                  &invf(1:5,i,j,k),invg(1:5,i,j,k),invh(1:5,i,j,k),gamma)

                cs_xi   = cs(i,j,k) * nablaxi(i,j,k)
                cs_eta  = cs(i,j,k) * nablaeta(i,j,k)
                cs_zeta = cs(i,j,k) * nablazeta(i,j,k)
                
                sigma_xi  =(sqrt( bigu_xi(i,j,k)*  bigu_xi(i,j,k) &
                      &+ laxfrismall * laxfrismall * cs_xi  *  cs_xi) + cs_xi)/jaco(i,j,k);
                
                sigma_eta =(sqrt( bigu_eta(i,j,k)* bigu_eta(i,j,k) &
                      &+ laxfrismall * laxfrismall * cs_eta * cs_eta) + cs_eta)/jaco(i,j,k);

                sigma_zeta=(sqrt(bigu_zeta(i,j,k)*bigu_zeta(i,j,k) &
                      &+ laxfrismall * laxfrismall * cs_zeta*cs_zeta) + cs_zeta)/jaco(i,j,k);
                              
               lf_sigma(1,i,j,k)=sigma_xi
               lf_sigma(2,i,j,k)=sigma_eta
               lf_sigma(3,i,j,k)=sigma_zeta
               do l=1,5
                   invfhat(l,i,j,k) = (invf(l,i,j,k) * dxidx(i,j,k) + &
                                       invg(l,i,j,k) * dxidy(i,j,k) + &
                                       invh(l,i,j,k) * dxidz(i,j,k) + &
                                     ucons0(l,i,j,k) * dxidt(i,j,k))/ jaco(i,j,k)
                   
                   invghat(l,i,j,k) = (invf(l,i,j,k) * detadx(i,j,k) + &
                                       invg(l,i,j,k) * detady(i,j,k) + &
                                       invh(l,i,j,k) * detadz(i,j,k) + &
                                     ucons0(l,i,j,k) * detadt(i,j,k))/jaco(i,j,k)
                   
                   invhhat(l,i,j,k) = (invf(l,i,j,k) * dzetadx(i,j,k) + &
                                       invg(l,i,j,k) * dzetady(i,j,k) + &
                                       invh(l,i,j,k) * dzetadz(i,j,k) + &
                                     ucons0(l,i,j,k) * dzetadt(i,j,k))/jaco(i,j,k)
                   
                   fp(l,i,j,k) = 0.5d0 * (invfhat(l,i,j,k) + sigma_xi   * ucons0(l,i,j,k));
                   gp(l,i,j,k) = 0.5d0 * (invghat(l,i,j,k) + sigma_eta  * ucons0(l,i,j,k));
                   hp(l,i,j,k) = 0.5d0 * (invhhat(l,i,j,k) + sigma_zeta * ucons0(l,i,j,k));
                   
                   fm(l,i,j,k) = 0.5d0 * (invfhat(l,i,j,k) - sigma_xi   * ucons0(l,i,j,k));
                   gm(l,i,j,k) = 0.5d0 * (invghat(l,i,j,k) - sigma_eta  * ucons0(l,i,j,k));  
                   hm(l,i,j,k) = 0.5d0 * (invhhat(l,i,j,k) - sigma_zeta * ucons0(l,i,j,k));
               
               enddo
            enddo
        enddo
    enddo

    
    
    call sf_lf_bound(lf_alpha(1),lf_sigma(1,:,:,:),nx_local,ny,nz_local,overlap)
    call sf_lf_bound(lf_alpha(2),lf_sigma(2,:,:,:),nx_local,ny,nz_local,overlap)
    call sf_lf_bound(lf_alpha(3),lf_sigma(3,:,:,:),nx_local,ny,nz_local,overlap)
    ! Spatially frozen smooth LF bound; constants have identically zero dissipation.
    do k=1-overlap,nz_local+overlap
    do j=1,ny
    do i=1-overlap,nx_local+overlap
      fp(:,i,j,k)=.5d0*(invfhat(:,i,j,k)+lf_alpha(1)*ucons0(:,i,j,k))
      fm(:,i,j,k)=.5d0*(invfhat(:,i,j,k)-lf_alpha(1)*ucons0(:,i,j,k))
      sigma_eta=lf_alpha(2)*sign(1.d0,jaco(i,j,k))
      sigma_zeta=lf_alpha(3)*sign(1.d0,jaco(i,j,k))
      gp(:,i,j,k)=.5d0*(invghat(:,i,j,k)+sigma_eta*ucons0(:,i,j,k))
      gm(:,i,j,k)=.5d0*(invghat(:,i,j,k)-sigma_eta*ucons0(:,i,j,k))
      hp(:,i,j,k)=.5d0*(invhhat(:,i,j,k)+sigma_zeta*ucons0(:,i,j,k))
      hm(:,i,j,k)=.5d0*(invhhat(:,i,j,k)-sigma_zeta*ucons0(:,i,j,k))
    enddo
    enddo
    enddo
    call sf_halo_scalar(u,nx_local,ny,nz_local,overlap,1)
    call sf_halo_scalar(v,nx_local,ny,nz_local,overlap,1)
    call sf_halo_scalar(w,nx_local,ny,nz_local,overlap,1)
    call sf_halo_scalar(t,nx_local,ny,nz_local,overlap,1)
    call sf_halo_vector(fp,nx_local,ny,nz_local,overlap,1)
    call sf_halo_vector(fm,nx_local,ny,nz_local,overlap,1)
    call sf_halo_vector(gp,nx_local,ny,nz_local,overlap,-1)
    call sf_halo_vector(gm,nx_local,ny,nz_local,overlap,-1)
    call sf_halo_vector(hp,nx_local,ny,nz_local,overlap,-1)
    call sf_halo_vector(hm,nx_local,ny,nz_local,overlap,-1)
    call sf_up_x(fpdxi,fp,nx_local,ny,nz_local,overlap)
    call sf_down_x(fmdxi,fm,nx_local,ny,nz_local,overlap)
    
    call sf_up_y(gpdeta,gp,nx_local,ny,nz_local,overlap)
    call sf_down_y(gmdeta,gm,nx_local,ny,nz_local,overlap)
    
    call sf_up_z(hpdzeta,hp,nx_local,ny,nz_local,overlap)
    call sf_down_z(hmdzeta,hm,nx_local,ny,nz_local,overlap)
    
    
